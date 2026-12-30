"""Nested integration in a likelihood-informed chart with the full change of variables."""
from condition import *
from scipy.special import logsumexp,ndtri
import time, json, os
for name,res,args in [('prepare',ptr,[ptr,ptr]),('freeprop',None,[ptr]),('propose',dbl,[ptr,ptr,ch,ptr,ptr,dbl]),
                      ('evaluate',None,[ptr,ct.c_int,ct.c_int,ct.c_int,ptr,ch,dbl,ptr,ptr])]:
    f=getattr(lib,name);f.argtypes=args;f.restype=res
def proposal(m,x,L,W,Q):
    n=m.nw
    # Exclude images from the fixed part of the normal equations. Update their
    # contribution for every sampled noise floor and inner orbit on the fly.
    J=np.empty((m.N,n))
    for j,r in enumerate(L.T):
        dx=r*.0001
        J[:,j]=(m.predict(x+dx)[0]-m.predict(x-dx)[0])/.0002
    Z=m.predict(x)[0]-m.y
    H=W[m.d['keep'].sum():]
    jma=12 if m.known else 6
    A=np.vstack([H@J,L[jma]/m.d['sma']])
    y=np.r_[H@Z,(x[jma]-m.d['ma'])/m.d['sma']]
    G=A.T@A
    return np.r_[x,L.ravel(),G.ravel(),A.T@y,J[m.icol].ravel(),Z[m.icol],np.linalg.slogdet(L)[1],7432.]
class Posterior:
    def __init__(self,m,h,scale=1.,preset='base',chart=None):
        self.m=m;self.h=h;self.n=m.nw;self.q=m.nw+7*len(h);self.s=scale
        assert h in HOSTS
        self.code=h.encode()
        self.preset=preset
        if chart is None:
            x,L,W,Q,self.cost,suc=design(m)
            if not suc:raise RuntimeError('linearization failed')
            chart=proposal(m,x,L,W,Q)
        else:self.cost=np.nan
        self.chart=chart
        self.prop=lib.prepare(m.ptr,addr(chart));self.free=lib.freeprop
        self.dim=self.q+3+m.nj+int(m.isgr.any())
        self.ns=[]
        if m.isgr.any():self.ns.append(0)
        self.ns.extend([1,2,3]+list(range(6,6+m.nj)))
        self.lo=np.r_[.003,.05,.004,0.,.020,.45,.25*m.d['jprior']]
        self.hi=np.r_[3.,8.,.20,.90,.020,.45,4.*m.d['jprior']]
        if m.d.get('free_era',False):
            assert m.isgr.any() and m.d.get('era',False) and preset!='era'
            self.lo[4]=.003;self.hi[4]=.50
            self.ns.append(4);self.dim+=1
        self.mina,self.maxa=.03,13.
        self.minb,self.maxb=.001,.1 # fraction of the total B subsystem mass
        self.pmin,self.pmax=10.,1000.
        self.emax=.8
        if preset=='cold':
            self.hi[0]=.10;self.hi[1]=2.;self.hi[2]=.08
        elif preset=='soft':
            self.lo[0]=.05;self.lo[1]=.5
        elif preset=='short':
            self.pmin,self.pmax=30.,400.
        elif preset=='fixed277':
            self.pmin=self.pmax=277.59
        elif preset=='era':
            self.lo[4]=.08
        elif preset=='coldG':
            self.hi[0]=.10
        elif preset=='binary':
            self.maxb=.5
        elif not (preset=='base' or preset.startswith('segment_')):raise ValueError(preset)
        self.fixed=np.r_[np.zeros(self.q),self.lo]
        if not m.isgr.any():self.fixed[self.q]=0.
        self.locs=self.q+np.array(self.ns)
        self.nshift=getattr(m,'nshift',0)
        if self.nshift:
            self.fixed=np.r_[self.fixed,np.zeros(self.nshift)]
            self.dim+=self.nshift
        self.ratio=np.log(self.hi[self.ns]/np.where(self.lo[self.ns]>0,self.lo[self.ns],1.))
        self.offsets=[]
        for t in h:
            lo,hi=(self.mina,self.maxa) if t=='A' else (self.minb,self.maxb)
            self.offsets.extend([(np.log(self.pmin),np.log(self.pmax)),(np.log(lo),np.log(hi)),(0.,self.emax),(-1.,1.)]+[(0.,2*np.pi)]*3)
        if preset.startswith('segment_'):
            _,left,right=preset.split('_')
            assert 'B' in h and self.pmin<=float(left)<float(right)<=self.pmax
            self.offsets[7*h.index('B')]=(np.log(float(left)),np.log(float(right)))
        self.zero=np.array([t[0] for t in self.offsets]);self.span=np.array([t[1]-t[0] for t in self.offsets])
    def __del__(self):
        if getattr(self,'prop',None):self.free(self.prop)
    def maps(self,U):
        # Every physical extra parameter except mass and period is linear in u.
        # The two logarithms are the sampled coordinates themselves.
        P=np.broadcast_to(self.fixed,(len(U),len(self.fixed))).copy()
        P[:,:self.n]=U[:,:self.n]
        if self.h:P[:,self.n:self.q]=self.zero+self.span*U[:,self.n:self.q]
        P[:,self.locs]*=np.exp(self.ratio*U[:,self.q:self.q+len(self.ns)])
        if self.nshift:
            P[:,-self.nshift:]=ndtri(np.clip(U[:,-self.nshift:],1.e-15,1.-1.e-15))
        P[:,self.q+3]=.90*U[:,self.q+self.ns.index(3)]
        return P
    def batch(self,U,ret=False):
        assert U.ndim==2 and U.shape[1]==self.dim
        P=self.maps(U);s=np.empty(len(P));x=np.zeros_like(P) if ret else None
        lib.evaluate(self.prop,len(P),P.shape[1],self.q,addr(P),self.code,self.s,addr(s),addr(x) if ret else None)
        s[s<=-1.e90]=-np.inf
        return (s,x) if ret else s
    def __call__(self,u):
        p=self.fixed.copy()
        p[:self.n]=u[:self.n]
        if self.h:p[self.n:self.q]=self.zero+self.span*u[self.n:self.q]
        p[self.locs]*=np.exp(self.ratio*u[self.q:self.q+len(self.ns)])
        if self.nshift:
            p[-self.nshift:]=ndtri(np.maximum(1.e-15,np.minimum(1.-1.e-15,u[-self.nshift:])))
        p[self.q+3]=.90*u[self.q+self.ns.index(3)]
        y=ct.c_double()
        lib.evaluate(self.prop,1,len(p),self.q,p.ctypes.data,self.code,self.s,ct.byref(y),None)
        return -np.inf if y.value<=-1.e90 else y.value
    def verify(self,n=12,rng=None):
        rng=np.random.default_rng(3741) if rng is None else rng
        U=rng.uniform(.25,.75,(n,self.dim));L,X=self.batch(U,True)
        assert np.allclose(L,[self(u) for u in U],rtol=1.e-11,atol=1.e-9)
        P=self.maps(U)
        errs=[]
        for i in np.flatnonzero(np.isfinite(L))[:4]:
            p=P[i];x=X[i];w=self.n
            def state(y):
                z=np.zeros(self.q)
                lj=lib.propose(self.prop,addr(y),self.code,p[self.q:].ctypes.data,addr(z),self.s)
                return z[:w],lj
            jac=state(p)[1]
            J=np.array([(state(p+e)[0]-state(p-e)[0])/.00002 for e in np.eye(w,len(p))*.00001])
            err=abs(jac-np.linalg.slogdet(J)[1])
            assert err<2.e-4,(err,w)
            assert abs(self.m.score(x[:self.q],self.h,x[self.q:])[0]+jac-L[i])<1.e-5
            errs.append(err)
        assert errs
        return max(errs)
def identity(u):return u
def save(path,**data):
    tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as f:np.savez_compressed(f,**data)
    tmp.replace(path)
def jsonsave(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    tmp.replace(path)
def run(k,model,seed,nlive,method='rwalk',scale=1.,preset='base',drop=None,folder='main',tol=.10,walks=50,data=None,hill=0.,instance=None):
    import dynesty
    start=time.time()
    m=Model(k,drop=drop,data=data) if instance is None else instance;h=HOSTS[model]
    if hill:
        assert preset in ('base','coldG','binary')
        lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
        lib.set_hill(m.ptr,hill)
    target=Posterior(m,h,scale,preset);verify=target.verify(n=400 if instance is not None else 12)
    d=D/'outputs'/folder;d.mkdir(parents=True,exist_ok=True)
    base=d/(f'{k}_M{model}_{seed}')
    rng=np.random.default_rng(seed)
    info=dict(hd=k,model=model,host=h,nlive=nlive,method=method,scale=scale,preset=preset,omit=drop,seed=seed,ndim=target.dim,
              center_chi2=float(target.cost) if np.isfinite(target.cost) else None,jacobian_error=verify,version=dynesty.__version__,walks=walks,
              job=os.environ.get('SLURM_ARRAY_JOB_ID','local'),task=os.environ.get('SLURM_ARRAY_TASK_ID','local'))
    if hill:info.update(hill=hill)
    print(info,flush=True)
    opts=dict(nlive=nlive,rstate=rng,bound='multi',sample=method,bootstrap=0,enlarge=1.35)
    if method=='rwalk':opts.update(walks=walks)
    if method=='rslice':opts.update(slices=7)
    ns=dynesty.NestedSampler(target,identity,target.dim,**opts)
    last=[0.]
    def progress(res,idx,ncall,**kwargs):
        if time.time()-last[0]>60:
            print('it',idx,'ncall',ncall,'logZ',round(res.logz,3),'remaining',round(res.delta_logz,3),'wall',int(time.time()-start),flush=True)
            last[0]=time.time()
    ns.run_nested(dlogz=tol,print_func=progress,print_progress=True)
    res=ns.results
    logw=res.logwt-logsumexp(res.logwt);z=res.logz[-1];err=res.logzerr[-1]
    # No posterior thinning for downstream integration. Work in chunks for prediction.
    ok=np.isfinite(logw)&(logw>-70.)
    logs,X=target.batch(res.samples[ok],True);L,M=m.batch(X,h)
    assert np.allclose(logs,res.logl[ok],rtol=1.e-8,atol=1.e-6)
    save(base.with_suffix('.npz'),x=X,lw=logw[ok],meta=M,u=res.samples[ok],chart=target.chart,
         logz=res.logz,logzerr=res.logzerr,ncall=res.ncall,logl=res.logl,logwt=res.logwt)
    info.update(logz=float(z),err=float(err),ncall=int(res.ncall.sum()),niter=int(res.niter),ess=float(1./np.exp(logw*2.).sum()),
                H=float(res.information[-1]),elapsed_s=time.time()-start,logmax=float(logs.max()),finite=int(len(X)))
    jsonsave(base.with_suffix('.json'),info)
    print('DONE',info,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('task',type=int);p.add_argument('--batch',type=int,default=0)
    p.add_argument('--nlive',type=int,default=440);p.add_argument('--folder',default='main');p.add_argument('--method',default='rwalk')
    p.add_argument('--tol',type=float,default=.09);p.add_argument('--walks',type=int,default=56)
    p.add_argument('--scale',type=float,default=1.);p.add_argument('--preset',default='base');p.add_argument('--drop',type=float,default=None)
    a=p.parse_args();i=a.task
    run(IDS[i%6],(i//6)%5,127400+i+1000*a.batch,a.nlive,a.method,a.scale,a.preset,a.drop,a.folder,a.tol,a.walks)

