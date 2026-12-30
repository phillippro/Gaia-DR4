"""Gl 229 A. Infer stellar RV recurrence and damping time in the wide fit.

Use all instrument series, the absolute A astrometry and the same B-A
measurements. Photometric or spectroscopic estimates do not enter as
likelihood terms. Vary HARPS seasonal calibration by including both
quadratures with normalized Gaussian priors. Both no-planet and planet
hypotheses get exactly the same nuisance terms. Independent era offsets.
"""
import os
assert os.environ.get('BD_SPIN')=='1'
from stellar import *
class Dynamic(Stellar):
    def R(self,s):
        if len(s)==self.nj+8:self.d['spin']=tuple(s[-2:])
        return super().R(s)
    def score(self,x,h='',s=None):
        assert s is not None and len(s)==8+self.nj
        x=np.ascontiguousarray(x);s=np.ascontiguousarray(s)
        assert h in HOSTS and len(x)==self.nw+7*len(h)
        m=np.zeros(23);r=lib.single(self.ptr,addr(x),h.encode(),addr(s),addr(m))
        return r,m
    def batch(self,X,h='',metadata=True):
        X=np.ascontiguousarray(X);q=self.nw+7*len(h)
        assert h in HOSTS and X.ndim==2 and X.shape[1]==q+self.nj+8
        z=np.empty(len(X));m=np.zeros((len(X),23)) if metadata else None
        lib.many(self.ptr,len(X),X.shape[1],q,addr(X),h.encode(),addr(z),addr(m) if metadata else None)
        return z,m
class RotPrior(Anchors):
    def __init__(self,m,*v,**kw):
        super().__init__(m,*v,**kw)
        n=len(self.fixed)
        lo,hi=m.d['spin_prior']
        self.fixed=np.r_[self.fixed,lo,6.]
        self.locs=np.r_[self.locs,n,n+1]
        self.ratio=np.r_[self.ratio,np.log([hi/lo,500./6.])]
        self.dim+=2
def series(i):
    # first column identifies one of the already validated data extractions
    return [(25,'wide','sw'),(26,'wide','swa'),(25,'rotation','sw'),(26,'rotation','swa'),
      (25,'rotation','swt'),(28,'rotation','s'),(27,'rotation','sw'),(24,'rotation','s'),
      (29,'rotation','sw'),(30,'rotation','sw'),(25,'wide','swt'),(27,'wide','sw'),
      (26,'rotation','swa3'),(26,'wide','swa3')][i]
def config_rot(i):
    ix,name,features=series(i)
    d=prepare(*[settings()[ix][j] for j in (0,2,3)])
    params(d,features)
    if '3' in features:d['act'][:,5:]*=2.
    d['spin_prior']=(10.,180.) if name=='wide' else (24.,35.)
    a=d['act']
    for j,key in enumerate(d['ins']):
        if key=='Gaia':continue
        mask=d['ii']==j
        t=d['tr'][mask]
        assert (np.diff(t)>=0.).all()
        a[mask,0]=-2.;a[mask,1]=np.r_[0.,np.diff(t)]
    return d
def validate():
    out=[]
    rng=np.random.default_rng(221834)
    for i in range(14):
        d=config_rot(i)
        m=Dynamic(K,data=d)
        q=RotPrior(m,'A',1.,'c_none_main')
        err=q.verify()
        u=rng.uniform(.17,.83,(56,q.dim))
        ll,x=q.batch(u,True)
        g=x[np.isfinite(ll)][:4,:]
        assert len(g)==4
        score,z=m.batch(g,'A')
        dense=max(abs(m.chi(b[:q.q],b[q.q:],'A')[2]-l) for l,b in zip(score,g))
        lo,hi=d['spin_prior']
        np.testing.assert_allclose(x[:,-2],lo*(hi/lo)**u[:,-2])
        np.testing.assert_allclose(x[:,-1],6.*(500./6.)**u[:,-1])
        old=prepare(*[settings()[series(i)[0]][j] for j in (0,2,3)])
        params(old,series(i)[2],tuple(g[0,-2:]))
        if '3' in series(i)[2]:old['act'][:,5:]*=2.
        m0=Stellar(K,data=old);base=m0.score(g[0,:q.q],'A',g[0,q.q:-2])[0]
        assert dense<3.e-5 and abs(base-score[0])<2.e-6,(i,dense,base,score)
        out.append(dict(i=i,dense=dense,conditional=abs(base-score[0]),jac=err,nrv=m.nr,lo=lo,hi=hi))
        print(out[-1],flush=True)
    write('rot_tests',out)
def plan():
    return [(i,k) for i in range(14) for k in (['none','c','yr','lit'] if i in [0,1,2,3,4,5,10] else ['none','c'])]
def folder_rot(i,k):return 'rot%02d_'%i+k
def run(ix):
    rep,t=divmod(ix,len(plan()))
    i,k=plan()[t]
    sample.Model=Dynamic;sample.Posterior=RotPrior
    sample.run(K,int(k!='none'),727150+ix,[700,800,1050][rep],['rwalk','rslice','rwalk'][rep],
      [1.,.96,1.05][rep],k+'_none_main',None,folder_rot(i,k),.067,78+rep*7,data=config_rot(i))
def results(reps=2):
    out=[]
    for i,k in plan():
        key,prior,features=series(i);j=int(k!='none');vel,_,drop,epoch=settings()[key]
        X,M,w,z,Z,E=load(K,j,[folder_rot(i,k)],reps)
        r=dict(i=i,settings=key,key=k,prior=prior,noise=features,extraction=vel,drop=drop,epoch=epoch,
               lnZ=z,nruns=len(Z),ess=ess(w),spread=np.ptp(Z),nominal=np.linalg.norm(E)/len(E))
        for a,val in enumerate(Z):r['z%d'%a]=val
        stats=dict(mb=M[:,5],awide=M[:,0],parallax=M[:,7],rr=X[:,9+7*j+3],rotation=X[:,-2],tau=X[:,-1])
        if j:
            orb=orbit_values(X,M,'A',9,0)
            stats.update({s:orb[s] for s in ('p','m','K','e','alpha','i')})
        for col,a in stats.items():
            for tag,v in zip(('025','16','50','84','975'),quant(a,w)):r[col+tag]=v
        for c,b in [(24,35),(27,31),(100,140)]:r['rot%d_%d'%(c,b)]=float(w[(X[:,-2]>c)&(X[:,-2]<b)].sum())
        out.append(r)
    write('rot_fits',out)
if __name__=='__main__':
    if sys.argv[1]=='check':validate()
    elif sys.argv[1]=='fit':run(int(sys.argv[2]))
    elif sys.argv[1]=='results':results()
