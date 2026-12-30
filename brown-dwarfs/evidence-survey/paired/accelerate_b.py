"""Improved proposal for P, e, phase, log K and omega of HD 89744 b.

A normalized mixture always includes a component over the original
unit prior. The other components use the RV-only local curvature as a
proposal. The density correction preserves the original evidence even
with an extra planet in RV/sky, and cancels exactly in each paired ratio.
"""
from planetary import *
from scipy.optimize import least_squares
from scipy.linalg import qr
from functools import lru_cache
from scipy.special import ndtri
import math
logp=math.log(264./250.);loga=math.log(100.)
scale=math.log(.001*T*KV*1000.*(1.4*(250./Y)**2)**(1./3.)/250.)
def unpack(u):
    return 250.*np.exp(u[0]*logp),.8*u[1],u[2],np.exp(scale+u[3]*loga),T*u[4]
def offset(a,b,c):
    # b is e expressed in prior units. c is cos i in prior units.
    return (math.log(4.*c*(1.-c)/(1.-(.8*b)**2))*.5-a*logp/3.)/loga
def phys(u,c,shift):
    y=u.copy()
    y[2]=(u[2]+shift[0])%1.;y[4]=(u[4]+shift[1])%1.
    y[3]=u[3]-offset(u[0],u[1],c)
    return y
@lru_cache(None)
def proposal(nasa=False):
    labels=[]
    x=np.array(ground('hd89744',{'nasa'} if nasa else set(),labels))
    t,y,s,g=x.T;y*=1000.;s*=1000.
    err=np.hypot(s,14.)
    M=np.array([(g==l)/err for l in range(len(labels))]).T
    Q=qr(M,mode='economic')[0]
    def de(v):
        z=v/err;return z-Q@(Q.T@z)
    def fn(u):
        period,e,m,K,w=unpack(u)
        _,b=orbit(t,period,e,m)
        pred=b@np.array([np.sin(w),np.cos(w)])*(K*np.sqrt(1.-e*e)*period/T)
        return de(pred-y)
    # Derive a phase and argument seed by profiling both RV quadratures.
    best=None
    for m in np.arange(160)/160.:
        _,b=orbit(t,256.76,.68,m)
        D=np.array([de(v) for v in b.T]).T
        a=np.linalg.lstsq(D,de(y),rcond=None)[0]
        rss=np.linalg.norm(de(y)-D@a)
        if best is None or rss<best[0]:
            best=rss,np.array([np.log(256.76/250.)/logp,.68/.8,m,
                          (np.log(np.linalg.norm(a)*T/(256.76*np.sqrt(1.-.68**2)))-scale)/loga,
                          np.arctan2(a[0],a[1])/T])
    r=least_squares(fn,best[1],xtol=1.e-10,ftol=1.e-10)
    assert r.success and r.cost<len(y)*5.
    mu=r.x.copy();shift=mu[[2,4]]-.5;mu[[2,4]]=.5
    C=np.linalg.inv(r.jac.T@r.jac)
    return mu,np.linalg.cholesky(C),shift,len(t),r.cost,unpack(r.x)
class Improved(Planetary):
    def __init__(self,which,model=0):
        super().__init__(which,model)
        self.mu,self.L,self.shift,*_=proposal('nasa' in self.tags)
        self.inv=np.linalg.inv(self.L)
        self.scales=np.array([1.5,4.,16.]) if 'wider' not in self.tags else np.array([2.8,7.,26.])
        self.prior=.10
        self.wt=np.array([.58,.23,.09])
        self.ct=np.cumsum(np.r_[self.prior,self.wt])
        self.cf=self.wt/((2.*np.pi)**2.5*np.prod(np.diag(self.L))*self.scales**5)
        self.mul=-.5/self.scales**2
        assert abs(self.ct[-1]-1.)<1.e-9 and not self.law and self.iSig==7-int('nasa' in self.tags)+int('afoe' in self.tags)
        self.jac=0.
    def draw(self,z):
        i=self.iSig;c=z[i+4]
        if c<=0 or c>=1:return None,0.
        u=np.array([z[i],z[i+1],z[i+2],z[i+3],z[i+6]])
        if u[0]<self.prior:
            u[0]/=self.prior
            d=offset(u[0],u[1],c)
            u[3]+=d
            v=self.inv@(u-self.mu)
        else:
            j=min(2,int(u[0]>=self.ct[1])+int(u[0]>=self.ct[2]))
            u[0]=(u[0]-self.ct[j])/self.wt[j]
            if u[0]<=0. or u[0]>=1.:return None,0.
            v=self.scales[j]*ndtri(u)
            u=self.mu+self.L@v
            if not(0.<u[0]<1. and 0.<u[1]<1. and 0.<u[2]<1. and 0.<u[4]<1.):return None,0.
            d=offset(u[0],u[1],c)
            if not d<u[3]<1.+d:return None,0.
        # The transformed unit prior has volume one. A normal component
        # sampled outside it has zero likelihood with no renormalization.
        den=self.prior+self.cf@np.exp(self.mul*(v@v))
        t=z.copy()
        t[i]=u[0];t[i+1]=u[1];t[i+2]=(u[2]+self.shift[0])%1.
        t[i+3]=u[3]-d;t[i+6]=(u[4]+self.shift[1])%1.
        return t,-math.log(den)
    def __call__(self,z):
        q,jac=self.draw(z)
        if q is None:return -1.e99
        self.jac=jac
        return super().__call__(q)+jac
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        # max_ll includes the proposal weight. The likelihood parts in m
        # have no correction, as in the original fits.
        x['proposal']='b_mix_wide' if 'wider' in self.tags else 'b_mix'
def check():
    from scipy.stats import qmc
    rng=np.random.default_rng(52237511)
    rows=[]
    for ext in ('','-angle','-csky','-cRV','-broadc','-nasa','-wider','-wideFrame','-afoe','-afoe-cut1'):
        c='hd89744-ground-hip'+ext
        a=[Improved(c,j) for j in range(4)]
        b=[Planetary(c,j) for j in range(4)]
        for j,h in enumerate(a):
            r=[]
            for _ in range(48):
                z=rng.random(h.dim);q,ld=h.draw(z)
                if q is None:continue
                assert np.min(q)>=0. and np.max(q)<=1.
                i=h.iSig
                t,logden=h.draw(z)
                u=q[[i,i+1,i+2,i+3,i+6]];u[3]+=offset(u[0],u[1],q[i+4])
                u[[2,4]]=(u[[2,4]]-h.shift)%1.
                from scipy.stats import multivariate_normal
                f=.1+sum(w*multivariate_normal.pdf(u,mean=h.mu,cov=(s*h.L)@(s*h.L).T) for s,w in zip(h.scales,h.wt))
                np.testing.assert_allclose(logden,-np.log(f),atol=1.e-6,rtol=0.)
                h0=b[j](q)
                if h0<-1.e80:continue
                r.append(abs(h(z)-ld-h0))
                s=b[j].u[80:87]
                speed=T*KV*s[3]/s[0]*np.sqrt((1.-s[4]**2)/(1.-s[1]**2))*1.e3
                np.testing.assert_allclose(speed,unpack(u)[3],rtol=1.e-9)
                if j:
                    col=h.iSig+7 if j&1 else h.dim-7
                    k=j&~1 if j&1 else j&~2
                    z0=np.r_[z[:col],z[col+7:]];p0,l0=a[k].draw(z0)
                    np.testing.assert_allclose(p0,np.r_[q[:col],q[col+7:]])
                    assert l0==ld
            assert len(r)>15 and max(r)<1.e-6
            rows.append(dict(case=c,j=j,n=len(r),maxerr=max(r)))
        # Sobol integral of constant and smooth functions over the old
        # cube, using all the mixture draws, including those in the tails.
        h=a[0];U=qmc.Sobol(h.dim,scramble=True,seed=1240811).random_base2(15)
        mean=np.zeros(1+h.dim)
        for z in U:
            q,jac=h.draw(z)
            if q is not None:mean[0]+=np.exp(jac);mean[1:]+=np.exp(jac)*q
        mean/=len(U)
        assert abs(mean[0]-1.)<.006 and np.max(abs(mean[1:]-.5))<.012
        print(c,proposal('nasa' in h.tags)[-1],mean[0],np.max(abs(mean[1:]-.5)),flush=True)
    write(P/'proposal_check.csv',rows)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    elif sys.argv[1]=='center':
        for k in (True,False):
            a=proposal(k);print(k,a[-1],a[3],a[4],np.diag(a[1]))
    else:
        search.Likelihood=Improved;search.ROOT=P.parent/'outputs'/'proposals'
        search.S=P/'proposals';search.main()
