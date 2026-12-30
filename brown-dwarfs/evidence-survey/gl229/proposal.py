"""A normalized, mass-conditional density for *proposals* only.

Learn the 16-parameter distribution from the inner-only posterior on its prior
unit cube. Keep the exact cube density and all observations in the target. Use
a diffuse Student tail and include draws outside the cube in the Monte Carlo
denominator with zero weight. For any supplied M_Ba+Bb the mass-axis marginal
of the proposal is divided out, even if the proposal density is very small.
"""
import numpy as np,sys
from scipy.special import logsumexp,gammaln
from binary import *
outdir=D.parent/'outputs'/('binary'+SUFFIX)
def cube(p,x):
    y=np.array(x,copy=True)
    y[...,2]=np.cos(y[...,2]*RAD)
    y[...,10:p.j_end]=np.log(y[...,10:p.j_end])
    return (y-p.lo)/p.scale
def source(kind):
    xs=[];ws=[];zs=[]
    for path in sorted(outdir.glob(kind+'_??.npz')):
        if path.stem[:-3]!=kind:continue
        with np.load(path) as u:
            w=u['logw'];xs.append(u['x']);ws.append(np.exp(w-logsumexp(w)));zs.append(float(u['lnZ']))
    assert xs,kind
    z=logsumexp(zs)-np.log(len(zs))
    return np.vstack(xs),np.concatenate(ws)/len(ws),z
def stats(x,w):
    mu=w@x
    dx=x-mu
    return mu,(w[:,None]*dx).T@dx
def fit(x,w,k,rng):
    # Stable EM in decorrelated coordinates. No density truncation.
    mu,C=stats(x,w)
    L=np.linalg.cholesky(C)
    y=(x-mu)@np.linalg.inv(L).T
    n,d=y.shape
    loc=.75*y[rng.choice(n,k,p=w/w.sum())]
    A=np.tile(np.eye(d),(k,1,1));prob=np.full(k,1./k)
    ll=-np.inf
    for it in range(75):
        B=np.linalg.inv(np.linalg.cholesky(A))
        const=np.log(prob)-.5*np.linalg.slogdet(A)[1]
        log=np.column_stack([const[j]-.5*np.sum(((y-loc[j])@B[j].T)**2,axis=1) for j in range(k)])
        iv=logsumexp(log,axis=1);new=w@iv
        if abs(new-ll)<5.e-6:break
        ll=new
        r=w[:,None]*np.exp(log-iv[:,None])
        prob=r.sum(0);assert prob.min()>0.
        for j in range(k):
            loc[j],s=stats(y,r[:,j]/prob[j])
            A[j]=s+.018*np.eye(d)
    # Give the data-driven components slight overdispersion.
    return prob,mu+loc@L.T,L@(1.075*A)@L.T,mu,C
def cond(loc,mat):
    # Order: inner total mass then everything else
    s=mat[:,0,0]
    grad=mat[:,1:,0]/s[:,None]
    Q=mat[:,1:,1:]-grad[:,:,None]*mat[:,None,0,1:]
    return s,grad,Q
def gaussianquad(D,B):
    return np.einsum('ij,ij->i',D@B,D)
class Mixture:
    def __init__(self,p,rng,k=7,n=18000,tail=.13,df=6):
        self.p=p;self.df=df;self.tail=tail;self.rng=rng
        x,w,self.norm=source(p.kind)
        self.x=x;self.w=w;self.center=w@x;self.idx=np.delete(np.arange(p.dim),6)
        sel=np.searchsorted(np.cumsum(w/w.sum()),(np.arange(n)+rng.uniform())/n)
        rng.shuffle(sel)
        y=cube(p,x[sel])[:,np.r_[6,self.idx]]
        np.testing.assert_allclose(p.transform(cube(p,x[0])),x[0])
        self.prob,A,B,a0,b0=fit(y,np.full(n,1./n),k,rng)
        self.k=k
        self.mu=np.vstack([A,a0])
        self.s,self.grad,self.Q=cond(self.mu,np.concatenate([B,b0[None]*1.20],0))
        self.L=np.linalg.cholesky(self.Q);self.C=np.linalg.inv(self.Q)
        self.d=d=p.dim-1
        self.lognorm=-.5*(d*np.log(TAU)+np.linalg.slogdet(self.Q)[1])
        self.lognorm[-1]+=gammaln((d+df)*.5)-gammaln(df*.5)+.5*d*np.log(2./df)
    def sample(self,mass):
        n=len(mass)
        z=(mass-self.p.lo[6])/self.p.scale[6]
        diff=z[:,None]-self.mu[:,0]
        cm=self.mu[:,1:]+self.grad*diff[:,:,None]
        s=self.s[:-1]
        logp=np.log(self.prob)-.5*(np.log(s)+diff[:,:-1]**2/s)
        logp-=logsumexp(logp,axis=1,keepdims=True)
        logp=np.column_stack([logp+np.log1p(-self.tail),np.full(n,np.log(self.tail))])
        labels=(self.rng.random((n,1))>np.cumsum(np.exp(logp),axis=1)).sum(1)
        tail=labels==self.k
        g=self.rng.normal(size=(n,self.d))
        g[tail]*=np.sqrt(self.df/self.rng.chisquare(self.df,size=(sum(tail),1)))
        out=cm[np.arange(n),labels]+(self.L[labels]@g[:,:,None])[...,0]
        dens=self.logdensity(out,cm,logp)
        packed=np.empty((n,self.p.dim))
        packed[:,6]=z;packed[:,self.idx]=out
        return packed,dens,labels
    def density(self,U):
        n=len(U)
        diff=U[:,6,None]-self.mu[:,0]
        cm=self.mu[:,1:]+self.grad*diff[:,:,None]
        s=self.s[:-1]
        logp=np.log(self.prob)-.5*(np.log(s)+diff[:,:-1]**2/s)
        logp-=logsumexp(logp,axis=1,keepdims=True)
        logp=np.column_stack([logp+np.log1p(-self.tail),np.full(n,np.log(self.tail))])
        return self.logdensity(U[:,self.idx],cm,logp)
    def logdensity(self,out,cm,logp):
        logv=logp+self.lognorm
        for j in range(self.k+1):
            r=gaussianquad(out-cm[:,j],self.C[j])
            if j==self.k:logv[:,j]-=.5*(self.df+self.d)*np.log1p(r/self.df)
            else:logv[:,j]-=.5*r
        return logsumexp(logv,axis=1)
    def verify(self,n=6):
        from scipy.stats import multivariate_normal,multivariate_t,norm
        mass=np.linspace(68.,73.,n)
        U,ll,_=self.sample(mass)
        np.testing.assert_allclose(self.density(U),ll,rtol=1.e-9)
        check=[]
        for u in U:
            s=u[0:];m=u[6];x=u[self.idx]
            logp=np.log(self.prob)+norm.logpdf(m,self.mu[:-1,0],np.sqrt(self.s[:-1]))
            p=np.r_[np.exp(logp-logsumexp(logp))*(1.-self.tail),self.tail]
            loc=self.mu[:,1:]+self.grad*(m-self.mu[:,0])[:,None]
            check.append(np.log(p@np.r_[[multivariate_normal.pdf(x,a,C) for a,C in zip(loc[:-1],self.Q[:-1])],
                                              multivariate_t.pdf(x,loc[-1],self.Q[-1],self.df)]))
        np.testing.assert_allclose(check,ll,rtol=1.e-8)
        return max(abs(np.array(check)-ll))
def preflight(kind='base',n=8192,seed=205774):
    rng=np.random.default_rng(seed)
    p=Phase(kind);m=Mixture(p,rng)
    print('mixture',m.prob,'conditional error vs scipy',m.verify(),flush=True)
    mass=np.full(n,71.80)
    # Check the full mass integral with a normalized Student proposal for that axis.
    mc=m.center[6];scale=(m.w@((m.x[:,6]-mc)**2))**.5*1.15
    x=rng.standard_t(6,n)
    mass=mc+scale*x
    from scipy.stats import t
    lm=t.logpdf(x,6)+np.log(p.scale[6]/scale)
    U,lq,tag=m.sample(mass)
    ok=((U>=0.)&(U<=1.)).all(1)
    draws=np.array([p.transform(u) for u in U[ok]])
    log=np.array([p.function(x) for x in draws])-lq[ok]-lm[ok]
    w=np.exp(log-logsumexp(log))
    delta=logsumexp(log)-np.log(n)-m.norm
    print(kind,'n',n,len(draws),'norm',m.norm,'difference',delta,'ESS',1./(w@w),'max',max(w),flush=True)
    rows=[]
    for j,name in enumerate(p.names):
        a=quant(m.x[:,j],m.w);b=quant(draws[:,j],w)
        rows.append(dict(model=kind,n=n,allowed=sum(ok),norm=m.norm,delta=delta,ess=1./(w@w),max_weight=max(w),
                          name=name,base16=a[0],base50=a[1],base84=a[2],is16=b[0],is50=b[1],is84=b[2]))
    write('recovery_'+kind,rows)
if __name__=='__main__':preflight(*sys.argv[1:])

