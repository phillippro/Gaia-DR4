"""Fit very rare stellar matches directly in each orbital hemisphere.

H0 and the physical A match share the wide binary chart, including
HD 4113 Ab. A mass-ratio mapping at fixed wide masses has unit Jacobian
in log mass. The full intersection/normalization enters the integrand.
Sample conditional on the sign of cos(i), with the prior Jacobian. Use
both halves with mass 1/2, even if their evidences differ considerably.
"""
import sys,os
extended=['13724','33632','19467','174429','176535','112863','206505','4113']
original=['206893','4747','984','182488','72946','190406']
keylist=extended+original
if __name__=='__main__':
    k=keylist[int(sys.argv[2])%14]
    os.environ['BD_LINKS']='1' if k in original+['13724'] else 'more'
from scaled_links import *
import sample
import dynesty
import math
from numpy.polynomial.legendre import leggauss
def lnmean(x):return logsumexp(x)-np.log(len(x))
def matched(q,ma,mb):
    # q is a *log* B-side mass fraction.
    s=((ma*MJ)**2*mb)**(1./3.)
    lo=max(.03,.001*s);hi=min(13.,.1*s)
    if hi<=lo or not lo<=math.exp(q)*s<=hi:return -np.inf
    return math.log(math.log(100.)/math.log(hi/lo))
class Caps:
    def __init__(self,g,sign=1,eps=1.e-5):
        assert g.side=='B'
        self.g=g
        self.sign=sign;self.eps=eps
        self.core=g.post
        self.dim=self.core.dim
        self.ix=g.n+3
        self.iz=12 if g.m.known else 6
        self.tau=math.log1p(1./eps)
        self.log=math.log(eps*self.tau)
        self.dest=np.zeros_like(self.core.fixed)
        self.pin()
    def pin(self):setlinks(self.g.m,15)
    def base(self,U):
        t=U[...,self.ix]
        q=U.copy()
        q[...,self.ix]=.5*(1.+self.sign*(1.-self.eps*np.expm1(self.tau*t)))
        return q,self.log+self.tau*t
    def batch(self,U,ret=False):
        self.pin()
        q,jac=self.base(U)
        l,x=self.core.batch(q,True)
        ok=np.isfinite(l)
        with np.errstate(divide='ignore'):l[ok]+=np.log(self.g.density(x[ok]))+jac[ok]
        return (l,x) if ret else l
    def __call__(self,u):
        # Same map as sample.Posterior. Keep the physical destination
        # so the matching prior can follow both wide-orbit masses.
        a=self.core;ix=self.ix
        t=u[ix]
        if self.g.k=='4113':u=a.adjust(u)
        p=a.fixed.copy();p[:a.n]=u[:a.n]
        p[a.n:a.q]=a.zero+a.span*u[a.n:a.q]
        p[ix]=self.sign*(1.-self.eps*math.expm1(self.tau*t))
        p[a.locs]*=np.exp(a.ratio*u[a.q:])
        p[a.q+3]=.90*u[a.q+a.ns.index(3)]
        out=ct.c_double()
        lib.evaluate(a.prop,1,len(p),a.q,p.ctypes.data,a.code,a.s,ct.byref(out),self.dest.ctypes.data)
        if out.value<=-1.e90:return -np.inf
        x=self.dest
        return out.value+matched(x[ix-2],x[self.iz],x[self.iz+1])+self.log+self.tau*t
    def check(self,seed=48495911):
        # Use an independently selected B posterior for comparisons. The
        # test checks the A score at the newly drawn orientation.
        rng=np.random.default_rng(seed)
        z,w=leggauss(100);u=np.zeros((len(z),self.dim));u[:,self.ix]=.5*(1.+z)
        v,j=self.base(u);a=abs(2*v[:,self.ix]-1.)
        for t in (0,1,2,5,11):assert abs(.5*w@(np.exp(j)*a**t)-1./(t+1.))<1.e-10
        U,l,X,n=self.g.draw(192,rng)
        U[:,self.ix]=rng.random(len(U));q,j=self.base(U)
        log,x=self.batch(U,True)
        val=np.array([self(u) for u in U])
        np.testing.assert_allclose(val,log,rtol=1.e-9,atol=.00001)
        mask=np.isfinite(log)
        assert sum(mask)>100
        g=self.g
        low,h=g.evaluate(q,0,15)
        np.testing.assert_allclose(low+h+j,log,rtol=1.e-9,atol=1.e-5)
        self.pin()
        return dict(n=sum(mask),check=max(abs(val[mask]-log[mask])),cross=max(abs((low+h+j)[mask]-log[mask])))
def task(i):
    a,j=divmod(i,len(keys));rep,side=divmod(a,2)
    return keys[j],rep,1-2*side,[.000003,.0008,.00003][rep]
def anchors(i):
    k,r,s,e=task(i);assert keys==keylist
    m=Model(k);null=Joint(m,r,0);g=Joint(m,r,2)
    np.testing.assert_allclose(null.post.chart,g.post.chart,atol=.00001)
    assert null.post.s==g.post.s
    return k,r,s,e,m,null,g
def run(i,nlive,n=12288):
    start=time.time()
    k,r,s,e,m,null,g=anchors(i)
    t=Caps(g,s,e)
    seed=1705110+i
    check=t.check(seed)
    rng=np.random.default_rng(seed)
    method=['rwalk','rslice','rwalk'][r];opt=dict(walks=66+4*r) if method=='rwalk' else dict(slices=7)
    ns=dynesty.NestedSampler(t,sample.identity,t.dim,nlive=nlive,rstate=rng,bound='multi',sample=method,
                          enlarge=1.35,bootstrap=0,**opt)
    watch=[0.]
    def progress(res,z,num,**kw):
        if time.time()>watch[0]+90:
            print(z,num,res.logz,res.delta_logz,time.time()-start,flush=True)
            watch[0]=time.time()
    ns.run_nested(dlogz=.06,print_func=progress)
    out=ns.results
    lw=out.logwt-logsumexp(out.logwt)
    ok=lw>-70.;U=out.samples[ok]
    L,X=t.batch(U,True)
    np.testing.assert_allclose(L,out.logl[ok],rtol=1.e-9,atol=1.e-5)
    w=np.exp(lw[ok]);w/=w.sum()
    ix=resamp(w,n,rng)
    V,A,_,_=null.draw(n,rng)
    # Common normalized coordinates on both sides, including the
    # polar-cap Jacobian and the intersection factor on the A side.
    fwd=np.concatenate([t.batch(insert(V,rng.random((n,7)),len(null.h),m.nw))-A for _ in range(5)])
    rev=L[ix]-null.get(drop(U[ix],len(null.h),m.nw))
    est,over=ratio(fwd,rev)
    split=[ratio(a,b)[0] for a,b in zip(np.array_split(fwd,12),np.array_split(rev,12))]
    z=float(out.logz[-1])
    par=dict(hd=k,rep=r,pole=s,eps=e,seed=seed,version=dynesty.__version__,nlive=nlive,method=method,
           ln_A0=est,overlap=over,split=np.std(split,ddof=1)/np.sqrt(12.),
           z=z,err=out.logzerr[-1],z0=null.z,nested=z-null.z,forward=lnmean(fwd),
           dyne_ess=ess(w),maxw=max(w),ncall=sum(out.ncall),elapsed=time.time()-start,**check)
    q=np.exp(X[:,g.n+1]);scale1=scale(X,m.nw)
    mm=X[:,13 if m.known else 7]
    p=np.exp(X[:,g.n])
    sini=np.sqrt(1.-X[:,g.n+3]**2)
    alpha=1000.*X[:,m.nw-1]*q*np.cbrt(mm/MJ*(p/YR)**2)
    rv=2*np.pi*alpha*.001*AU/(X[:,m.nw-1]*p*86400.)*sini/np.sqrt(1.-X[:,g.n+2]**2)
    for key,y in [('p',p),('q',q),('mA',q*scale1),('mB',q*mm),('sini',sini),('alpha',alpha),('K',rv)]:
        for tag,yy in zip(['05','50','95'],quant(y,w,[.05,.50,.95])):par[key+tag]=yy
    nm='caps_%s_%d_%s'%(k,r,'p' if s>0 else 'm')
    (D/'outputs'/'scaled_caps').mkdir(exist_ok=True)
    sample.save(D/'outputs'/'scaled_caps'/(nm+'.npz'),u=U,x=X,logw=np.log(w),lnL=L,logz=out.logz,seed=seed)
    write(nm,[par]);print(par,flush=True)
def checkall(i):
    rows=[]
    for r in range(3):
        k,j,s,e,m,null,g=anchors(i+2*r*len(keys))
        for sign in (-1,1):
            t=Caps(g,sign,e);test=t.check()
            rows.append(dict(hd=k,rep=j,sign=sign,eps=e,**test))
            print(rows[-1],flush=True)
    write('capvalidate_'+k,rows)
if __name__=='__main__':
    idx=int(sys.argv[2])
    if sys.argv[1]=='run':run(idx,*map(int,sys.argv[3:]))
    else:checkall(idx)

