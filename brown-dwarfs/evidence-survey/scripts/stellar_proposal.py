"""An evaluable proposal for an eccentric inner orbit in a small frequency band.

Fit a few Gaussian components to separate pilot runs. Draw from normalized,
heavier-tailed Student components with untruncated support, augmented with a
uniform prior component. Unphysical draws may never be retried. They supply
zero weight to the forward integral. The scaled velocity coordinates use
a reference star of one solar mass, never the unknown outer orbit.
"""
import numpy as np
from scipy.special import logsumexp,gammaln

def factor(C):
    L=np.linalg.cholesky(C)
    return L,np.linalg.inv(L).T,np.log(L.diagonal()).sum()

def learn(X,k,rng,epochs=37):
    # Stable EM with independent k-means++ seeding. This is proposal-only.
    n,d=X.shape
    idx=[rng.integers(n)]
    dd=np.full(n,np.inf)
    while len(idx)<k:
        dd=np.minimum(dd,np.sum((X-X[idx[-1]])**2,axis=1))
        if dd.sum()<=0.:break
        idx.append(rng.choice(n,p=dd/dd.sum()))
    k=len(idx);C=np.cov(X.T)+np.eye(d)*.08
    parts=[(1./k,z,C) for z in X[idx]]
    prev=-np.inf
    for _ in range(epochs):
        resp=[]
        for wt,mu,C in parts:
            L,R,ld=factor(C)
            resp.append(np.log(wt)-ld-.5*np.sum(((X-mu)@R)**2,axis=1))
        den=logsumexp(resp,axis=0)
        if den.mean()-prev<1.e-6:break
        prev=den.mean()
        weights=np.exp(resp-den);new=[]
        for w in weights:
            v=w.sum()
            if v<max(4,n*.001):continue
            mu=w@X/v
            C=((X-mu).T*w)@(X-mu)/v+np.eye(d)*5.e-4
            new.append((v/n,mu,C))
        if not new:break
        norm=sum(p for p,m,C in new);parts=[(p/norm,m,C) for p,m,C in new]
    return parts

class BandGuide:
    def __init__(self,data,t,low,high,speed,rng,km=(2,7),prior=.15,df=6.,scale=1.08):
        self.prior=prior;self.df=df
        self.width=np.log(high/low);self.left=np.log(low)
        self.masslog=np.log(13./.03);self.base=np.log(.03)
        self.span=np.ptp(t);self.epoch=np.mean(t);self.speed=speed
        phase=data[:,6]+2.*np.pi*self.epoch*np.exp(-data[:,0])
        self.shift=.5-np.angle(np.exp(1j*phase).mean())/(2.*np.pi)
        y=self.forward(data)
        self.mean=y.mean(0);self.scale=np.maximum(y.std(0),[.0001,.0004,.0004,.012,.012])
        self.jac0=np.log(self.scale).sum()
        Y=(y-self.mean)/self.scale
        self.parts=[]
        for k in km:
            for w,m,C in learn(Y,k,rng):
                L,R,ld=factor(C*scale**2)
                self.parts.append((w/len(km),m,L,R,ld))
        assert abs(sum(z[0] for z in self.parts)-1.)<1.e-11
        d=5
        self.logc=gammaln((df+d)*.5)-gammaln(df*.5)-.5*d*np.log(df*np.pi)
    def forward(self,x):
        p,m,e,ci,O,om,l=x.T
        P=np.exp(p)
        K=self.speed(1.,P,ci)*np.exp(m)
        phase=(l/(2.*np.pi)+self.epoch/P+self.shift)%1.
        return np.c_[self.span/P,e,phase,K*np.sin(om),K*np.cos(om)]
    def inverse(self,y,ci,O):
        f,e,v,a,b=y.T
        P=self.span/f
        l=2.*np.pi*((v-self.shift-self.epoch/P)%1.)
        m=np.hypot(a,b)/self.speed(1.,P,ci)
        return np.c_[np.log(P),np.log(m),e,ci,O,np.arctan2(a,b)%(2.*np.pi),l]
    def logratio(self,x):
        y=self.forward(x)
        Y=(y-self.mean)/self.scale
        # Relative to dlogP dlogM de dcos(i) dOmega domega dl.
        # Uniform node and inclination cancel. Phase in cycles, omega
        # in radians. det(dy/d(logP,e,l/(2pi),logM,omega))=f*K^2.
        logp=-np.log(y[:,0]*self.width*.8*self.masslog*2.*np.pi*(y[:,3]**2+y[:,4]**2))
        T=[]
        for w,m,L,R,ld in self.parts:
            q=np.sum(((Y-m)@R)**2,axis=1)
            T.append(np.log(w)+self.logc-ld-.5*(self.df+5.)*np.log1p(q/self.df))
        h=logsumexp(T,axis=0)-self.jac0
        return np.logaddexp(np.log(self.prior),np.log1p(-self.prior)+h-logp)
    def drawprior(self,n,rng):
        u=rng.random((n,7))
        return np.array([self.left,self.base,0.,-1.,0.,0.,0.])+u*np.array(
            [self.width,self.masslog,.8,2.,2*np.pi,2*np.pi,2*np.pi])
    def draw(self,n,rng):
        x=self.drawprior(n,rng)
        coeff=[self.prior]+[(1.-self.prior)*z[0] for z in self.parts]
        ix=rng.choice(len(coeff),size=n,p=coeff)
        ok=np.ones(n,dtype=bool)
        for j,(w,m,L,R,ld) in enumerate(self.parts):
            ind=np.flatnonzero(ix==j+1)
            chi=rng.chisquare(self.df,size=len(ind))
            u=rng.normal(size=(len(ind),5))*np.sqrt(self.df/chi)[:,None]
            y=self.mean+(u@L.T+m)*self.scale
            f,e,v,a,b=y.T
            good=(f>self.span*np.exp(-self.left-self.width))&(f<=self.span*np.exp(-self.left))
            good&=(e>=0.)&(e<.8)&(v>=0.)&(v<1.)
            ok[ind[~good]]=False
            sel=ind[good]
            z=self.inverse(y[good],x[sel,3],x[sel,4])
            yes=(z[:,1]>=self.base)&(z[:,1]<self.base+self.masslog)
            ok[sel[~yes]]=False;x[sel[yes]]=z[yes]
            if yes.any():np.testing.assert_allclose(self.forward(z[yes]),y[good][yes],rtol=1.e-8,atol=1.e-9)
        return x,ok
    def verify(self,x):
        # Finite-difference change of variables including phase shift,
        # the frequency derivative and the period-dependent speed.
        y=self.forward(x)
        z=self.inverse(y,x[:,3],x[:,4])
        np.testing.assert_allclose(np.exp(1j*x),np.exp(1j*z),rtol=0.,atol=1.e-9)
        mask=(y[:,2]>.02)&(y[:,2]<.98)
        a=x[mask][:25]
        assert len(a)
        A=[]
        for j in [0,1,2,5,6]:
            u=np.eye(7)[j]*1.e-6
            A.append((self.forward(a+u)-self.forward(a-u))/(2.e-6))
        J=np.stack(A,axis=1)
        b=self.forward(a)
        rel=abs(np.linalg.det(J))/(b[:,0]*(b[:,3]**2+b[:,4]**2)/(2.*np.pi))
        assert np.max(abs(rel-1.))<1.e-5
        return np.max(abs(rel-1.))
if __name__=='__main__':
    rng=np.random.default_rng(6524)
    def scale(ma,p,ci):return 148.*p**(-1./3.)*np.sqrt(1.-ci**2)
    for period in [16.,79.,347.]:
        t=np.linspace(-5700.,3400.,300)
        X=rng.normal(size=(4500,7))*[.001,.25,.04,.13,.5,.26,.83]+[np.log(period),-1.,.5,.24,3.,2.,3.]
        p=BandGuide(X,t,.99*period,1.01*period,scale,rng)
        z,yes=p.draw(200000,rng)
        w=np.exp(-p.logratio(z))*yes
        assert abs(w.mean()-1.)<.03
        print(period,'jac',p.verify(z[:100]),'accept',yes.mean(),'prior',w.mean(),
              'marginals',w@z[:,[2,3]]/len(w),flush=True)
        assert abs(w@z[:,2]/len(w)-.4)<.015 and abs(w@z[:,3]/len(w))<.018
