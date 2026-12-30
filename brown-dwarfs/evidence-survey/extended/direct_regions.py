"""Dedicated, independently seeded fits in target mass-period windows.
These are conditional tests, using neither the profile approximation nor
subtraction of two independent log normalizations for the primary result.
The complete posterior for a smaller model is shared with the full fits.
"""
from analysis import *
from scipy.stats import qmc
sys.path.insert(1,str(HERE.parent/'scripts'))
from region_bridge import one,ess
S=HERE/'restricted'
root_old=sr.ROOT
sr.ROOT=root_old.parent/'extdirect';sr.S=S
def case_id(c,r):
    return c+'_'+r
def source(c,j,r):
    return root_old/(sr.stamp(c,j,r)+'.npz')
regions={'last':(100.,300.,.08,.10),'tail':(100.,300.,.05,.10),'large':(100.,300.,.03,.10),
    'fourfive':(100.,300.,4.,5.),'two':(100.,300.,1.5,2.5),'one':(60.,130.,1.,1.8),
    'middle':(30.,100.,.08,.10),'latest':(208.,300.,.08,.10)}
class Target(Fit):
    def __init__(self,tag,j):
        case,reg=tag.split('_')
        item,_,m=reg.partition('M')
        if m:
            key=case.split('-')[0];old=ll.SCALES[key]
            base=ll.setup(case)[-1]
            ll.SCALES[key]=(old[0],float(m))
        try:super().__init__(case,j)
        finally:
            if m:ll.SCALES[key]=old
        if m:np.testing.assert_allclose(np.delete(self.meta,3),np.delete(base,3),atol=1.e-14,rtol=0.)
        assert not self.close and j in [2,3]
        self.a,self.b,l,u=regions[item]
        self.mass=self.meta[3]*J
        self.l,self.h=(l/self.mass,u/self.mass) if u>1. else (l,u)
        assert .001<=self.l<self.h<=.10000000001
        self.volume=math.log(self.h/self.l)*math.log(self.b/self.a)/math.log(30.)/math.log(100.)
    def vector(self,z):
        p=super().vector(z)
        p[21]=self.a*(self.b/self.a)**z[-7]
        p[24]=self.l*(self.h/self.l)**z[-4]*(self.meta[3]*(p[21]/Y)**2)**(1./3)
        return p
def verify(c,g,j,n=6):
    h=Target(case_id(c,g),j);low=Fit(c,j-2)
    a=Fit(c,j)
    rng=np.random.default_rng(913736)
    assert a.dim==h.dim==low.dim+7
    err=0.
    for z in rng.uniform(.015,.985,(n,h.dim)):
        q=h.l*(h.h/h.l)**z[-4]
        P=h.a*(h.b/h.a)**z[-7]
        u=z.copy();u[-4]=math.log(q/.001)/math.log(100.);u[-7]=math.log(P/10.)/math.log(30.)
        pv=a.vector(u).copy();pv[24]*=(h.mass/(a.meta[3]*J))**(1/3)
        x,p,m=h.get(z)
        assert h.l<m[51]<h.h and h.a<p[21]<h.b
        np.testing.assert_allclose(p,pv,rtol=1.e-12,atol=1.e-12)
        err=max(err,abs(x-independent(a,pv)[-1]))
    assert err<3.e-6,(c,g,j,err)
    return dict(case=c,region=g,model=j,n=n,mass=h.mass,error=err)
def run(c,g,j,r,live,expo,existing=False):
    S.mkdir(exist_ok=True)
    label=case_id(c,g)
    sr.Likelihood=Target
    if not existing:sr.one(label,j,r,live)
    a,b=Fit(c,j-2),Target(label,j)
    k=sr.seed(label,j,r,806910)
    rng=np.random.default_rng(k)
    U=qmc.Sobol(7,scramble=True,seed=rng).random_base2(expo)
    with np.load(source(c,j-2,r%2)) as f:
        w=f['w'];ix=rng.choice(len(w),len(U),p=w)
        xx=f['U'][ix];v=f['ll'][ix];Z=float(f['logz'])
        np.testing.assert_allclose(sr.logvalues(a,xx[:32]),v[:32],atol=1.e-6,rtol=0.)
        forward=sr.logvalues(b,np.c_[xx,U])-v
    with np.load(sr.root(label,j,r)) as f:
        z=f['U'];w=f['w'];ell=f['ll']
        np.testing.assert_allclose(sr.logvalues(b,z[:32]),ell[:32],atol=1.e-6,rtol=0.)
        back=ell-sr.logvalues(a,z[:,:-7])
        x=one(1.,forward,ix,back,w,np.ones(len(ix),bool),np.ones(len(w),bool))
        dz=float(f['logz'])-Z
        meta=f['meta'];q=meta[:,51]
        assert b.l-1.e-10<q.min()<=q.max()<b.h+1.e-10
        np.testing.assert_allclose(meta[:,5],b.mass,atol=1.e-9,rtol=0.)
    p=np.exp(forward-logsumexp(forward))
    halves=[logsumexp(t)-math.log(len(t)) for t in np.split(forward,2)]
    row=dict(case=c,region=g,edge='B0' if j==2 else 'AB_A',rep=r,source_rep=r%2,seed=k,
        mass=b.mass,p0=b.a,p1=b.b,q0=b.l,q1=b.h,volume=b.volume,n=len(U),nested=dz,
        forward=logsumexp(forward)-math.log(len(U)),forward_eff=ess(p),forward_max=p.max(),
        forward_half=abs(halves[0]-halves[1]),**x)
    write(S/('path_'+sr.stamp(label,j,r)+'.csv'),[row]);print(row,flush=True)
if __name__=='__main__':
    action=sys.argv[1];cases=[x.split(':') for x in sys.argv[2].split(',')]
    if action=='check':
        v=[verify(c,g,j) for c,g in cases for j in [2,3]]
        write(HERE/sys.argv[3],v);print(len(v),max(x['error'] for x in v))
    else:
        idx=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
        r,i=divmod(idx//2,len(cases))
        c,g=cases[i];run(c,g,idx%2+2,r+int(sys.argv[5]),int(sys.argv[3]),int(sys.argv[4]),action=='path')
