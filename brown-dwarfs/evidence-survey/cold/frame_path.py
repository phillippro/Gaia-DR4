"""Bridge joint stellar posteriors between sky calibrations.
At both ends the same stellar velocity prior and data apply.
The tilted path refits the orbit and jitter at each new sky covariance.
"""
from residual_path import *
from accel_diag import posterior
class Change(Target):
    def __init__(self,key,case,frame,dest,rg,rep):
        super().__init__(key,case,frame,'A',rg)
        self.rep=rep;self.dest=dest;self.h2=build(key,dest)
        self.adjust=axis_factor(dest)/self.factor
        self.flipok=False
    def sample(self,n):
        rg=self.rg;k=self.key
        fn=fromaligned if k=='w14'else anchor
        v,self.unique,self.ess=fn(k,self.frame,self.case,self.rep,n,rg)
        x,z=v['x'],v['z'];g=self.g
        p,e,t,w,K=x.T
        a=np.c_[np.log(p/g.p),rl.wrap(w+T*(g.epoch-t)/p-g.lam),e*np.cos(w),e*np.sin(w),np.log(K/g.k),z[:,6],rl.wrap(z[:,7]),np.log(z[:,:2]/.006)/9.]
        xx,zz=self.params(a)
        self.gap=max(abs(solve(self.h,zz,1)[:,0]-v['keep'][:,0]))
        assert self.gap<2.e-5,self.gap
        return a
    def evaluate(self,a):
        g=self.g
        p=g.logp(a[:,:5]/g.step)
        p[(abs(a[:,5])>=1.)|(np.min(a[:,7:9],1)<0.)|(np.max(a[:,7:9],1)>1.)]=-np.inf
        t=np.flatnonzero(np.isfinite(p));L=np.zeros(len(p))
        for s in vf.chunks(t,1024):
            use=t[s];x,z=self.params(a[use]);l0=solve(self.h,z,1)[:,0]
            p[use]+=self.d.loglike(self.d.v-vf.rv(self.d.t,x))+l0
            z[:,5]*=self.adjust
            L[use]=solve(self.h2,z,1)[:,0]-l0
        return p,L
    def finish(self,a,r):
        x,z=self.params(a);z[:,5]*=self.adjust
        h=self.h2;n=len(a);rg=self.rg
        data=solve(h,z,1);qr=checks(h,z,data,1)
        masses=starmass(self.key,rg.random(n))if self.key!='w14'else np.clip(rg.normal(.75,.06,n),.5,1.)
        m,axis=vf.mphys(x[:,0],x[:,1],x[:,4],masses,np.sqrt(1.-a[:,5]**2))
        A=[];sel=rg.choice(n,min(n,2048),replace=False)
        for i in sel:
            v,err=posterior(h,z[i],data[i],rg);qr=max(qr,err)
            A.append(v[11:15])
        assert qr<2.e-5
        b=np.array(A);w=np.full(n,1./n);u=np.full(len(b),1./len(b))
        nulls=[]
        for model in [self.h,h]:
            v=[grid_noise(model,None,p)[0]for p in [122,172]]
            assert abs(v[0]-v[1])<.0001,(v,self.dest)
            nulls.append(v[1])
        r.update(qr=qr,gap=self.gap,ess_anchor=self.ess,unique=self.unique,nH=h.ng-h.nGaia,acc=h.meta[5],origin0=nulls[0],destination0=nulls[1],
                 gain=r['Z']-nulls[1]+nulls[0])
        for k,y in [('east',b[:,0]),('north',b[:,1]),('A',np.hypot(*b[:,:2].T)),('B',np.hypot(*b[:,2:].T))]:
            vf.qstats(r,k,y,u)
        for k,y in [('P',x[:,0]),('K',x[:,4]),('m',m),('e',x[:,1]),('ja',z[:,0]),('jb',z[:,1]),('pi',data[:,1]),('alpha',data[:,1]*z[:,5])]:
            vf.qstats(r,k,y,w)
        for band in ['short','wide']:
            draws=[]
            for j in range(4):
                zs=z.copy()
                zs[:,9:16]=inner(band,None,rg.random((n,7)),float(systems[self.key]['fiducial_B_jupiter']))[0]
                plus=solve(h,zs,3);zs[:,14]+=np.pi;neg=solve(h,zs,3)
                draws.append(np.logaddexp(plus[:,0],neg[:,0])-np.log(2.)-data[:,0])
            ll=logsumexp(draws,axis=0)-np.log(len(draws))
            r['add_'+band]=vf.logmean(ll);wt=vf.norm(ll);r['ess_'+band]=1./(wt@wt)
        print(self.key,self.dest,r['Z'],r['gain'],r['P50'],r['m50'],r['A50'],r['add_wide'],flush=True)
        return dict(x=x,z=z,star=masses,mass=m,keep=data,grad=b,idx=sel)
def run(tag,config,rep,power,ngen):
    key,case,frame,dest=config.split('/')
    seed=vf.nums(f'skychange{tag}_{config}_{rep}_{power}_{ngen}');rg=np.random.default_rng(seed)
    t=Change(key,case,frame,dest,rg,rep)
    a,Z,log=temper(t,1<<power,ngen)
    lab=config.replace('/','_')+'_'+str(rep)
    r=dict(key=key,rv=case,frame=frame,dest=dest,rep=rep,seed=seed,N=len(a),sweeps=ngen,steps=len(log),Z=Z,
           min_acc=min(v['acceptance']for v in log),mean_acc=np.mean([v['acceptance']for v in log]),parents=log[-1]['unique'],sec=log[-1]['seconds'])
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    store=vf.STORE/tag;store.mkdir(exist_ok=True,parents=True)
    vf.save(path/('stages_'+lab+'.csv'),log)
    result=t.finish(a,r)
    vf.save(path/('fit_'+lab+'.csv'),[r])
    np.savez_compressed(store/(lab+'.npz'),a=a,**result)
if __name__=='__main__':
    tag,cfg,power,ngen=sys.argv[1:5];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));a=cfg.split(',');rep,j=divmod(i,len(a))
    run(tag,a[j],rep,int(power),int(ngen))
