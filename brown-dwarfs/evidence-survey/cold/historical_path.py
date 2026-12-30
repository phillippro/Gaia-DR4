"""Refit Tycho and Gaia simultaneously using a Keplerian perturbation.
Start from an independent conditional sample of the Gaia and RV model,
then temper in the new historical likelihood, updating both orbits.
"""
from long13 import *
from datetime import date,timedelta
def dates():
    return np.array([2451544.5+(date(y,1,15)-date(2000,1,1)).days for y in [2027,2028,2029,2030,2032,2035]],float)
class Historical(Long):
    def __init__(self,source,config,cat,rg,rep):
        key,case,frame,dest,law=config.split('/')
        super().__init__(key,case,frame,dest,law,rg,rep)
        assert self.host=='A'and not self.slow
        self.rep=rep;self.spec=source;self.cat=cat
        self.label=config.replace('/','_')+'_'+str(rep)
        self.obs=match(build(key,dest),cat[:2],float(cat[3:]),True)
    def sample(self,n):
        with np.load(vf.STORE/self.spec/(self.label+'.npz'))as f:
            a=f['a'];take=self.rg.choice(len(a),n,replace=False)
            self.prev=vf.logmean(f[self.cat])
            w=vf.norm(f[self.cat])
            self.ess=1./(w@w)
            values=a[take];u=self.extra(values)[1]
            self.gap=max(abs(f[self.cat][take]-exact(self.obs,u,5)[:,0]+solve(self.g1,u,5)[:,0]))
            assert self.gap<2.e-5
        return values
    def evaluate(self,a):
        p=self.g.logp(a[:,:5]/self.g.step)
        b=a[:,self.bounded+[7,8]]
        good=np.isfinite(p)&(abs(a[:,5])<1.)&(b.min(1)>0.)&(b.max(1)<1.)
        p[~good]=-np.inf
        idx=np.flatnonzero(good);ll=np.zeros(len(a));d=self.d
        for sect in vf.chunks(idx,1024):
            ii=idx[sect]
            x,z,v,mass,admit,m,ms=self.extra(a[ii])
            L=solve(self.g1,z,5)[:,0]
            r=d.v-vf.rv(d.t,x)-vf.rv(d.t,v)
            p[ii]+=d.loglike(r)+L
            ll[ii]=exact(self.obs,z,5)[:,0]-L
        return p,ll
    def finish(self,a,r):
        n=len(a);x,z,v,mass,guard,m,ms=self.extra(a)
        h=self.obs
        obs=exact(h,z,5);qr=verify(h,z,5,obs)
        vcheck=checkrv(v[:20],z[:20,16:])
        assert vcheck<.0001
        weights=np.full(n,1./n)
        axis=((ms+(mass+m)/J)*(v[:,0]/Y)**2)**(1./3.)
        ar=axis*(1.-v[:,1])/((1.+x[:,1])*((ms+m/J)*(x[:,0]/Y)**2)**(1./3.))
        assert np.all((ar>5.)==guard)
        r.update(ess_prev=self.ess,direct=self.prev,gap=self.gap,err=self.prev-r['predict'],qr=qr,velocity=vcheck,
             planet=np.mean(mass<13.),bd=np.mean((mass>=13.)&(mass<80.)),star=np.mean(mass>=80.),guard=guard.mean())
        # Velocity changes of the outer component alone. Inner SB1 motion
        # must be fitted on new epochs before these can be compared.
        dra=dates()
        alt=vf.rv(np.r_[vf.tdb(ll.JD),dra],v)
        vals=dict(P=v[:,0],M=mass,e=v[:,1],K=v[:,4],a=axis,alpha=z[:,19]*obs[:,1],
                  ratio=ar,pi=obs[:,1],ja=z[:,0],jb=z[:,1],P0=x[:,0],m0=m,delta27=alt[:,1]-alt[:,0])
        for j,year in enumerate([28,29,30,32,35],start=2):
            b=alt[:,j]-alt[:,1]
            vals['dv'+str(year)]=b
            for s in [10,50,100,300]:
                r[f'p{year}_{s}']=np.mean(abs(b)>s)
        for k,u in vals.items():vf.qstats(r,k,u,weights)
        for band in ('short','wide'):
            result=[]
            for i in range(6):
                zs=z.copy()
                zs[:,9:16]=inner(band,None,self.rg.random((n,7)),self.b0)[0]
                A=exact(h,zs,7);zs[:,14]+=np.pi
                B=exact(h,zs,7)
                if i==0:r['qr']=max(r['qr'],verify(h,zs,7,B))
                result.append(np.logaddexp(A[:,0],B[:,0])-np.log(2.)-obs[:,0])
            L=logsumexp(result,axis=0)-np.log(len(result))
            r['B_'+band]=vf.logmean(L)
            w=vf.norm(L);r['ess_'+band]=1./(w@w)
        print(self.label,self.cat,r['predict'],r['direct'],r['err'],r['M50'],r['P50'],r['B_wide'],flush=True)
        return dict(z=z,x=x,spec=v,obs=obs,m0=m,ms=ms,ma=mass,guard=ar,dates=dra,vel=alt)
def run(tag,source,config,cat,rep,power,ngen):
    key,case,frame,dest,law=config.split('/')
    seed=vf.nums(f'historical{tag}_{config}_{cat}_{rep}_{power}_{ngen}');rg=np.random.default_rng(seed)
    t=Historical(source,config,cat,rg,rep)
    a,Z,log=temper(t,1<<power,ngen)
    name=t.label+'_'+cat
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    store=vf.STORE/tag;store.mkdir(exist_ok=True,parents=True)
    vf.save(path/('stages_'+name+'.csv'),log)
    r=dict(key=key,rv=case,frame=frame,dest=dest,law=law,catalog=cat,rep=rep,seed=seed,N=len(a),sweeps=ngen,steps=len(log),
           min_acc=min(v['acceptance']for v in log),mean_acc=np.mean([v['acceptance']for v in log]),parents=log[-1]['unique'],
           predict=Z,sec=log[-1]['seconds'])
    out=t.finish(a,r)
    vf.save(path/('fit_'+name+'.csv'),[r])
    np.savez_compressed(store/(name+'.npz'),a=a,**out)
if __name__=='__main__':
    tag,source,cfg,power,ngen=sys.argv[1:6]
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'));a=cfg.split(',');rep,j=divmod(i,len(a))
    conf,cat=a[j].rsplit('/',1)
    run(tag,source,conf,cat,rep,int(power),int(ngen))
