"""Independent integral with the companion period and mass prior restricted
at sampling time. The other host, if active, has its original full prior.

The small model is identical to the corresponding paired track fit and
reused verbatim. The restricted larger fit has fresh samples. Integrate the
extra parameters from both sides and check against a one-way prior average.
These are targeted constraints on a sensitivity-selected source.
"""
from mass import *
import time
from region_bridge import ess
S=P/'restricted'
REGIONS={
  'long':(100.,300.,.001,.10),
  'low':(100.,300.,.001,.01),'mid':(100.,300.,.01,.03),
  'large':(100.,300.,.03,.10),'tail':(100.,300.,.05,.10),
  'last':(100.,300.,.08,.10),'inter':(30.,100.,.03,.10),
  'fast':(10.,30.,.03,.10),'allbig':(10.,300.,.03,.10)
}
class Target(Extended):
    def __init__(self,tag,j):
        case,self.region=tag.split('_')
        super().__init__(case,j)
        assert not self.close and j in (2,3)
        self.a,self.b,self.l,self.h=REGIONS[self.region]
        self.area=math.log(self.b/self.a)/math.log(30.)*math.log(self.h/self.l)/math.log(100.)
    def vector(self,z):
        p=super().vector(z)
        p[21]=self.a*(self.b/self.a)**z[-7]
        p[24]=self.l*(self.h/self.l)**z[-4]*(self.meta[3]*(p[21]/Y)**2)**(1./3)
        return p
    def restore(self,z):
        u=z.copy()
        u[-7]=(math.log(self.a/10.)+math.log(self.b/self.a)*z[-7])/math.log(30.)
        u[-4]=(math.log(self.l/.001)+math.log(self.h/self.l)*z[-4])/math.log(100.)
        return u
def proof():
    rng=np.random.default_rng(775791);res=[]
    for c in ('g210','g210-t','g210-angle','g210-light','g210-rvs'):
        for j in (2,3):
            h=Extended(c,j);areas=0.
            for key in REGIONS:
                b=Target(c+'_'+key,j)
                mx=0.
                if key in ('low','mid','large'):areas+=b.area
                for u in rng.uniform(.01,.99,(12,h.dim)):
                    a,p,m=b.get(u);z,q,d=h.get(b.restore(u))
                    assert a>-1.e80
                    np.testing.assert_allclose(p,q,rtol=1.e-12,atol=1.e-11)
                    assert b.l<m[51]<b.h and b.a<p[21]<b.b
                    mx=max(mx,abs(a-z))
                assert mx<2.e-5
                res.append(dict(case=c,j=j,region=key,n=12,diff=mx,area=b.area))
            assert abs(areas-math.log(3.)/math.log(30.))<1.e-12
    S.mkdir(exist_ok=True)
    write(S/'check.csv',res);print(len(res),max(y['diff'] for y in res))
def run(c,g,k,r,live,exponent):
    S.mkdir(exist_ok=True);j=k-2
    tag=c+'_'+g
    search.Likelihood=Target
    search.name=lambda lab,i,r:S/('fit_'+search.stamp(lab,i,r)+'.csv')
    search.one(tag,k,r,live)
    a,b=Extended(c,j),Target(tag,k)
    rng=np.random.default_rng(search.seed(tag,k,r,220920))
    U=qmc.Sobol(7,scramble=True,seed=rng).random_base2(exponent)
    with np.load(search.root(c,j,r%2)) as s:
        w=s['w'];ix=rng.choice(len(w),len(U),p=w)
        z=np.c_[s['U'][ix],U]
        f=search.logvalues(b,z)-s['ll'][ix]
        dz=-float(s['logz'])
        np.testing.assert_allclose(search.logvalues(a,z[:32,:-7]),s['ll'][ix[:32]],rtol=0.,atol=1.e-6)
    with np.load(search.root(tag,k,r)) as s:
        z=s['U'];u=s['w'];l=s['ll'];dz+=float(s['logz'])
        np.testing.assert_allclose(search.logvalues(b,z[:32]),l[:32],rtol=0.,atol=1.e-6)
        back=l-search.logvalues(a,z[:,:-7])
        result=one(1.,f,ix,back,u,np.ones(len(f),bool),np.ones(len(u),bool))
        coeff=s['meta'][:,51]
        assert min(coeff)>=b.l-1.e-9 and max(coeff)<=b.h+1.e-9
    prior=logsumexp(f)-math.log(len(U));weights=np.exp(f-logsumexp(f))
    halves=[logsumexp(d)-math.log(len(d)) for d in np.split(f,2)]
    row=dict(case=c,region=g,label='B0' if j==0 else 'AB_A',rep=r,smaller_rep=r%2,
        p0=b.a,p1=b.b,q0=b.l,q1=b.h,n=len(f),volume=b.area,nested=dz,forward=prior,
        forward_eff=ess(weights),forward_max=weights.max(),forward_half=abs(halves[0]-halves[1]),**result)
    write(S/('b_'+search.stamp(tag,k,r)+'.csv'),[row]);print(row,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':proof()
    else:
        i=int(sys.argv[1]);v=sys.argv[2].split(',')
        t,p=divmod(i,2);r,a=divmod(t,len(v))
        c,g=v[a].split(':')
        run(c,g,p+2,r,int(sys.argv[3]),int(sys.argv[4]))

