"""Independent path to normalized orbital likelihoods.

Start from the proper orbit and noise priors, without initial orbits or
catalogue constraints. Temper the full velocity and two-track likelihood
and retain its normalizer. In particular a draw from an RV-only chain
need not approximate the far tail relevant to a sky displacement on B.
"""
from bright import *
from rvhosts import starmass
from scipy.optimize import brentq
def init_orbit(g,n,rg):
    u=rg.random((n,5))
    a=g.lo+(g.hi-g.lo)*u
    r=g.sig*np.sqrt(-2.*np.log1p(-u[:,2]*(1.-np.exp(-.5*(g.cap/g.sig)**2))))
    a[:,2]=r*np.cos(T*u[:,3]);a[:,3]=r*np.sin(T*u[:,3])
    return a
def fold(x):
    # Reflect at the unit interval boundaries, preserving symmetry.
    return 1.-abs((x%2.)-1.)
def stepsize(L,b,tol):
    def f(z):
        w=vf.norm((z-b)*L)
        return 1./(len(L)*(w@w))-tol
    if f(1.)>=0.:return 1.
    return brentq(f,b,1.,xtol=1.e-12)
def systematic(w,rg):
    n=len(w)
    o=rg.permutation(n)
    a=w[o].cumsum();a[-1]=1.
    return o[np.searchsorted(a,(np.arange(n)+rg.random())/n)]
class Target:
    def __init__(self,key,case,frame,loc,rg):
        self.key=key;self.case=case;self.frame=frame;self.loc=loc
        self.rg=rg;self.d=vf.dataset(key,case);self.g=rl.Orb(self.d)
        self.h=build(key,frame);self.factor=axis_factor(frame)
        self.mask={'A':1,'B':2}[loc];self.periodic=[1,6]
        self.blocks=[[0,1,2,3,4],[1,2,3],[0,1],[2,3],[4,5],[5,6],[7],[8],[7,8],list(range(7)),list(range(9))]
        self.flipok=key in ('w03','w02')
    def sample(self,n):
        a=init_orbit(self.g,n,self.rg)
        u=self.rg.random((n,4))
        return np.c_[a,2.*u[:,0]-1.,T*(u[:,1]-.5),u[:,2:]]
    def wrap(self,x):
        x[:,self.periodic]=rl.wrap(x[:,self.periodic])
        # Leave moves outside the cos i and jitter boundaries rejected.
        # Independent reflection of correlated moves could bias densities.
        return x
    def flip(self,x):
        x[:,1]+=np.pi;x[:,2:4]*=-1.;x[:,6]+=np.pi
        return self.wrap(x)
    def params(self,a):
        x=self.g.decode(a[:,:5]/self.g.step)
        y=stellar(x,a[:,5],a[:,6]);y[:,3]*=self.factor
        z=np.zeros((len(y),23))
        z[:,:2]=.006*np.exp(9.*a[:,7:9]);z[:,2]=1.;z[:,9]=1.
        if self.loc=='A':z[:,2:9]=y
        else:
            z[:,9:16]=y;z[:,14]+=np.pi
        return x,z
    def evaluate(self,a):
        g=self.g
        p=g.logp(a[:,:5]/g.step)
        p[(abs(a[:,5])>=1.)|(np.min(a[:,7:9],1)<0.)|(np.max(a[:,7:9],1)>1.)]=-np.inf
        # Additive prior constants cancel for all mutation steps. Initial
        # sampling is from the normalized prior, including both signs.
        t=np.flatnonzero(np.isfinite(p));L=np.full(len(p),-1.e100)
        if not len(t):return p,L
        x,z=self.params(a[t])
        for s in vf.chunks(t):
            L[t[s]]=self.d.loglike(self.d.v-vf.rv(self.d.t,x[s]))+solve(self.h,z[s],self.mask)[:,0]
        assert np.all(np.isfinite(L))
        return p,L
    def output(self,a,base,folder,label):
        x,z=self.params(a);h=self.h
        obs=solve(h,z,self.mask)
        qr=checks(h,z,obs,self.mask)
        assert qr<1.e-5
        mass=starmass(self.key,self.rg.random(len(a)))
        m,L=vf.mphys(x[:,0],x[:,1],x[:,4],mass,np.sqrt(1.-a[:,5]**2))
        if self.loc=='B':
            err=max(abs(check.matrix(z[i,9:16])[:2]+check.matrix(zz)[:2]).max()for i,zz in enumerate(stellar(x[:8],a[:8,5],a[:8,6])*np.array([1,1,1,self.factor,1,1,1])))
            assert err<1.e-8
        w=np.full(len(x),1./len(x))
        null=grid_noise(h,None,148)[0]
        rv0=self.d.loglike(self.d.v[None,:])[0]
        if self.key in ('w05','w07','w13'):
            rv0=sum(b.reference(self.d.v[None,b.sl],384)[0]for b in self.d.groups)
        row=dict(**base,qr=qr,sky0=null,rv0=rv0,over_null=base['Z']-null-rv0)
        for k,v in [('period',x[:,0]),('e',x[:,1]),('K',x[:,4]),('mass',m),('incl',np.degrees(np.arccos(-a[:,5]))),('node',np.degrees(a[:,6])),
                    ('ja',z[:,0]),('jb',z[:,1]),('pi',obs[:,1]),('alpha',obs[:,1]*L*self.factor)]:
            vf.qstats(row,k,v,w)
        vf.save(folder/('fit_'+label+'.csv'),[row])
        print(label,row['Z'],row['over_null'],row['period50'],row['K50'],row['mass50'],row['ja50'],row['jb50'],qr,flush=True)
        return dict(x=x,z=z,mass=m,star=mass,keep=obs)
def mutate(target,a,p,L,b,ngen):
    rg=target.rg
    n=len(a);assert n%2==0
    m=n//2;allcols=list(range(a.shape[1]))
    proposed=0;accepted=0
    for generation in range(ngen):
        co=allcols if generation%2==0 else target.blocks[rg.integers(len(target.blocks))]
        zz=rg.permutation(n)
        halves=[zz[:m],zz[m:]]
        # Change one half conditional on the other, with symmetric
        # ordered differences. Wrap angular differences only.
        for x,y in [halves,halves[::-1]]:
            h=a[x].copy()
            if target.flipok and generation==ngen-1:
                flip=rg.random(m)<.5
                h[flip]=target.flip(h[flip])
            else:
                j=rg.integers(m,size=m);k=(j+rg.integers(1,m,size=m))%m
                delta=a[y[j]]-a[y[k]]
                delta[:,target.periodic]=rl.wrap(delta[:,target.periodic])
                v=rg.random(m)
                s0=2.38/np.sqrt(2.*len(co))
                factor=np.select([v<.18,v<.35,v<.65],[1.,.22*s0,.55*s0],default=s0)
                h[:,co]+=delta[:,co]*factor[:,None]+rg.normal(size=(m,len(co)))*1.e-7
                h=target.wrap(h)
            pp,ll=target.evaluate(h)
            test=pp-p[x]+b*(ll-L[x])
            choose=np.log(rg.random(m))<test
            a[x[choose]]=h[choose];p[x[choose]]=pp[choose];L[x[choose]]=ll[choose]
            proposed+=m;accepted+=sum(choose)
    return accepted/proposed
def temper(target,n,steps,tol=.76):
    a=target.sample(n);p,L=target.evaluate(a)
    assert np.isfinite(p).all()and np.isfinite(L).all()
    b=0.;Z=0.;origin=np.arange(n)
    schedule=[];start=monotonic()
    while b<1.:
        nxt=stepsize(L,b,tol)
        assert nxt>b and len(schedule)<260,(b,nxt)
        dw=(nxt-b)*L
        logstep=vf.logmean(dw);Z+=logstep
        wt=vf.norm(dw);u=systematic(wt,target.rg)
        parents=len(np.unique(u));origin=origin[u];a=a[u];p=p[u];L=L[u]
        b=nxt
        accept=mutate(target,a,p,L,b,steps+(4 if b==1. else 0))
        now=dict(step=len(schedule),beta=b,dz=logstep,Z=Z,direct_ess=1./(wt@wt),parents=parents,unique=len(np.unique(origin)),
             acceptance=accept,best=max(L),avg=np.mean(L),seconds=monotonic()-start)
        if len(schedule)%15==0:print(now,flush=True)
        schedule.append(now)
    assert np.isfinite(a).all() and abs(sum(t['dz']for t in schedule)-Z)<1.e-7
    return a,Z,schedule
def run(tag,config,rep,power,ngen):
    key,case,frame,loc=config.split('/')
    seed=vf.nums(f'starjob{tag}_{config}_{rep}_{power}_{ngen}');rg=np.random.default_rng(seed)
    t=Target(key,case,frame,loc,rg)
    a,Z,log=temper(t,1<<power,ngen)
    lab=config.replace('/','_')+'_'+str(rep)
    base=dict(key=key,rv=case,frame=frame,loc=loc,rep=rep,seed=seed,N=len(a),sweeps=ngen,steps=len(log),
              min_acc=min(r['acceptance']for r in log),mean_acc=np.mean([r['acceptance']for r in log]),parents=log[-1]['unique'],Z=Z,sec=log[-1]['seconds'])
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    store=vf.STORE/tag;store.mkdir(exist_ok=True,parents=True)
    vf.save(path/('stages_'+lab+'.csv'),log)
    result=t.output(a,base,path,lab)
    np.savez_compressed(store/(lab+'.npz'),a=a,**result)
if __name__=='__main__':
    tag,cfg,power,ngen=sys.argv[1:5];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));a=cfg.split(',');rep,j=divmod(i,len(a))
    run(tag,a[j],rep,int(power),int(ngen))

