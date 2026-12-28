"""Marked Poisson likelihood. Nuisance coefficients are different in the two surveys."""
from dataclasses import dataclass
from functools import lru_cache
from scipy.optimize import minimize,brentq
from catalogues import *
from disks import profile,WIDTH
import time
@dataclass
class Fit:
    b:np.ndarray
    score:float
    loglike:float
    slope:float
    evaluations:int
    error:float

def matrix(c,survey,smooth='period',fe=True):
    rv=survey!='Gaia'
    x=np.log(c.a/2.45)
    lq=np.log(c.q/(2. if rv else 8.))
    h=np.log(c.m)
    f={'rate':np.ones_like(x),'host':h,'mass':lq,'mass_change':np.maximum(np.log(c.q/8.),0.),
       'tilt':x,'bend':x*x,'host_tilt':x*h,'mass_tilt':x*lq}
    widths=[4.,3.,1.4,1.,2.5,1.5,3.,.8]
    if survey=='RV' and fe:
        f['metal']=c.z;widths+=[4.]
    if smooth in ('period','flex','wide','strict','broad_period'):
        f['period']=profile('period',c.m,c.a,c.p,width=.13 if smooth=='broad_period' else WIDTH)
        widths+=[1.]
    if smooth in ('flex','cubic'):
        f.update(cubic=x**3,host_bend=h*x*x,mass_bend=lq*x*x,mass_host=lq*h)
        widths+=[.65,1.3,.5,1.]
    if smooth=='wide':widths=[2.5*v for v in widths]
    if smooth=='strict':widths=[.5*v if k!='rate' else v for k,v in zip(f,widths)]
    if smooth=='power':
        for name in ['bend','host_tilt','mass_tilt']:
            j=list(f).index(name)
            widths.pop(j);del f[name]
    if smooth=='simple':
        for name in ['host_tilt','mass_tilt']:
            j=list(f).index(name)
            widths.pop(j);del f[name]
    X=np.column_stack(list(f.values())).astype(float)
    return X,list(f),np.array(widths)

def halo(c,shape,band,width):
    hv=profile(shape,c.m,c.a,c.p,width)
    ok=(c.q>=.3)&(c.q<20.)
    if band=='heavy':ok=(c.q>=5.)&(c.q<20.)
    elif band=='jupiter':ok=(c.q>=.5)&(c.q<2.)
    elif band=='light':ok=(c.q>=.3)&(c.q<5.)
    elif band=='common':ok=(c.q>=2.)&(c.q<20.)
    elif band=='all':ok=np.ones(len(hv),bool)
    elif band=='lowhost':ok&=c.m<.8
    elif band=='highhost':ok&=c.m>=1.
    elif band!='planet':raise ValueError(band)
    return hv*ok

class Likelihood:
    def __init__(self,data,smooth='period',fe=True):
        self.data=data;self.smooth=smooth;self.fe=fe
        obs,sel=data.event,data.selection
        X,names,width=matrix(obs,data.name,smooth,fe)
        self.columns=names
        self.ne=len(obs);self.n=len(data.keys)
        self.X=np.concatenate([X,matrix(sel,data.name,smooth,fe)[0]])
        self.w=np.concatenate([obs.w,sel.w])
        self.y=data.owner
        self.w0=data.bg;self.constant=sum(data.const)
        self.prior_center=np.zeros(len(width))
        self.prior_center[0]=-4.3 if data.name!='Gaia' else -6.4
        self.invvar=1/width**2
        self.delta=np.zeros(len(self.w))
        self.cache={}
        self.nuisance=len(width)
        self.start=self.prior_center.copy()
        self.start[0]=np.log(max(1.,self.n-self.constant)/sum(sel.w))
        self.start[2]=-.3
        self.start[5 if smooth!='power' else 4]=-0.25 if smooth!='power' else 0.
        self.transform=None
        self.zero=None
    def template(self,shape='fixed',band='planet',width=WIDTH):
        self.shape=shape;self.band=band;self.width=width
        self.delta=np.r_[halo(self.data.event,shape,band,width),halo(self.data.selection,shape,band,width)]
        self.cache={}
        if self.zero is not None:
            val=self.calc(self.zero.b,0.)
            self.cache[0.]=Fit(self.zero.b,self.zero.score,self.zero.loglike,val[2],0,self.zero.error)
        return self
    def base(self,b):
        return self.w*np.exp(np.clip(self.X@b,-55,45))
    def calc(self,b,a,full=False):
        # Events sum over mutually exclusive orbital alternatives. Exposures are a separate integral.
        k=self.ne
        exp0=self.base(b)
        magn=1.+a*self.delta
        pred=exp0*magn
        den=rowsum(pred[:k],self.y,self.n)+self.w0
        loglike=np.sum(np.log(den))-np.sum(pred[k:])-self.constant
        penalty=b-self.prior_center
        score=loglike-.5*np.sum(self.invvar*penalty**2)
        d=pred.copy()
        d[:k]/=den[self.y]
        d[k:]*=-1
        grad=self.X.T@d-self.invvar*penalty
        r=self.delta/magn
        slope=d@r
        if not full:return score,grad,slope,loglike
        X=self.X
        W=np.stack([rowsum(d[:k]*o,self.y,self.n) for o in X[:k].T],axis=1)
        U=rowsum(d[:k]*r[:k],self.y,self.n)
        inf=W.T@W-(X.T*d)@X+np.diag(self.invvar)
        cross=W.T@U-X.T@(d*r)
        eig=np.linalg.eigvalsh(inf)
        info=U@U-cross@np.linalg.solve(inf,cross)
        dcomp=d[:k]
        return dict(score=score,loglike=loglike,slope=slope,grad=grad,information=inf,cross=cross,min_eigen=min(eig),
          info=info,log_event=np.log(den),bg=self.w0/den,selection=pred[k:],prob=dcomp,
          nuisance_mark=W,amplitude_mark=U,efficient_mark=U-W@np.linalg.solve(inf,cross))
    def whiten(self,b):
        exposure=self.X[self.ne:]
        weight=self.base(b)[self.ne:]
        C=(exposure.T*weight)@exposure+np.diag(self.invvar)
        self.transform=np.linalg.inv(np.linalg.cholesky(C).T)
    def fit(self,amp=0.,initial=None):
        a=float(amp)
        if a in self.cache and initial is None:return self.cache[a]
        if self.transform is None:self.whiten(self.start)
        T=self.transform
        if initial is None:
            initial=min(self.cache.items(),key=lambda x:abs(x[0]-a))[1].b if self.cache else self.start
        def f(z):
            val=self.calc(initial+T@z,a)
            return -val[0],-T.T@val[1]
        result=minimize(f,np.zeros(self.nuisance),jac=True,method='BFGS',options={'gtol':4.e-6,'maxiter':200})
        beta=initial+T@result.x
        ll,g,sl,lk=self.calc(beta,a)
        err=max(abs(T.T@g))
        if not np.isfinite(ll) or err>.002:raise RuntimeError((a,result.message,err))
        sol=Fit(beta,ll,lk,sl,result.nfev,err)
        self.cache[a]=sol
        if a==0.:
            self.zero=sol
            self.whiten(beta)
        return sol
    def sub(self,fold):
        return Likelihood(self.data.sub(fold),self.smooth,self.fe).template(self.shape,self.band,self.width)
    def report(self,fit,amp=0.):
        diag=self.calc(fit.b,amp,True)
        rows=[dict(name=k,estimate=v,sd=np.sqrt(max(0,w))) for k,v,w in zip(self.columns,fit.b,np.diag(np.linalg.inv(diag['information'])))]
        return rows,diag

class Joint:
    """Shared physical amplitude, independent smooth occurrence models."""
    def __init__(self,*terms):
        self.terms=terms
        self.label='+'.join(u.data.name for u in terms)
    def template(self,*args,**kwargs):
        for term in self.terms:term.template(*args,**kwargs)
        return self
    def score(self,A):
        return sum(x.fit(A).score for x in self.terms)
    def slope(self,A):
        return sum(x.fit(A).slope for x in self.terms)
    def delta(self,A):return self.score(A)-self.score(0.)
    def best(self,cap=16.):
        self.score(0.)
        if self.slope(0.)<=0:return 0.
        edge=1.
        while edge<cap and self.slope(edge)>0:edge*=2
        if self.slope(edge)>=0.:return edge
        return brentq(self.slope,0.,edge,xtol=.002)
    def report(self,interval=False):
        current=self.terms[0]
        null=self.score(0.)
        both=self.score(1.)
        peak=self.best()
        d=self.score(peak)-null
        lower=upper=np.nan
        if interval:
            def diff(x):return self.delta(x)-d+1.920729
            if diff(0.)<0.:lower=brentq(diff,0.,peak,xtol=.003)
            else:lower=0.
            hi=max(2.,peak*2.)
            while hi<64. and diff(hi)>0.:hi*=2
            upper=brentq(diff,peak,hi,xtol=.003) if diff(hi)<0. else np.inf
        return dict(sample=self.label,n=sum(t.n for t in self.terms),background=current.smooth,feature=current.shape,
             band=current.band,width=current.width,score0=null,slope0=self.slope(0.),A=peak,delta=d,doubling=both-null,
             lower=lower,upper=upper)

if __name__=='__main__':
    import sys
    t=time.monotonic()
    for key in (sys.argv[1:] or ['Gaia']):
        data=gdata() if key=='Gaia' else rdata()
        test=Likelihood(data).template()
        start=test.fit(0.)
        vals,diag=test.report(start)
        print('elapsed',round(time.monotonic()-t,2),key,'null',start,flush=True)
        print('curvature',diag['info'],'twin_fraction',diag['bg'].mean(),'expected',diag['selection'].sum(),flush=True)
        for name in ['fixed','small_grains']:
            stat=Joint(test).template(name)
            print(stat.report(),round(time.monotonic()-t,2),flush=True)
