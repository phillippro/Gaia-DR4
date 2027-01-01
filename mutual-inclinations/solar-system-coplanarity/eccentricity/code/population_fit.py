"""Continuous eccentricity–inclination models on a selected set of systems."""
from dataclasses import dataclass,replace
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import ndtr,expit,logit,erf,roots_legendre
from orbits import (CAP,JS,SOLAR,SMIN,SMAX,SPAN,RAD,scale,predictors,fisher_cdf,
                    half_cdf,fisher,half,coeff,ecc_ratios,array)

FMIN=max(f(JS,SMAX) for f in (half_cdf,fisher_cdf))
FMAX=min(f(JS,SMIN) for f in (half_cdf,fisher_cdf))
LOGF=np.log(FMAX/FMIN)
MODELS=('half_normal','two_fisher')

def fisher_prior_density(f,n=48):
    """Induced density under ordered log-uniform scales and a uniform weight.

    Scale pairs straddle the requested CDF. Map both triangles in the
    rectangle from their common singular corner. The high end is computed
    from the survival probabilities, retaining all digits.
    """
    f=np.atleast_1d(f)
    assert ((f>FMIN-1.e-12)&(f<FMAX)).all()
    x,w=roots_legendre(n);x=.5*(x+1.);w=.5*w
    # Resolve the thin strip on the hot side for f extremely close to one.
    w=w*2*x;x=x*x
    u,v=np.meshgrid(x,x,indexing='ij')
    wt=np.outer(w,w)*u
    r=np.r_[u.ravel(),(u*v).ravel()]
    q=np.r_[(u*v).ravel(),u.ravel()]
    m=np.tile(wt.ravel(),2)
    d=2*np.sin(.5*JS*RAD)**2
    s=np.sqrt(-d/np.log1p(-f))/RAD
    # For F >= FMIN the inverse has exp(-2/s^2)<1.e-60.
    np.testing.assert_allclose(fisher_cdf(JS,s),f,atol=2e-15,rtol=0)
    a=np.log(s/SMIN);b=np.log(SMAX/s)
    val=[]
    for j in range(0,len(f),64):
        block=slice(j,j+64)
        # Survival hot - survival cold. Evaluate the exponential difference
        # without cancellation. The exact hot finite-sphere correction matters.
        lam=-np.log1p(-f[block,None])
        h=lam*np.exp(-2*b[block,None]*q)
        diff=lam*(np.expm1(2*a[block,None]*r)-np.expm1(-2*b[block,None]*q))
        den=-np.exp(-h)*np.expm1(-diff)
        den+=np.expm1(-h)*np.exp(-2*h/d)/(-np.expm1(-2*h/d))
        assert (den>0).all()
        val.append((1./den)@m)
    return 2*a*b*np.concatenate(val)/(SPAN**2)

@lru_cache(None)
def matched_spline():
    # Tabulate densely near the small-scale limit. For larger fractions
    # compute the two-dimensional integral directly.
    top=logit(FMAX)
    t=np.r_[np.linspace(logit(FMIN),top-1.,760,endpoint=False),np.linspace(top-1.,top-.2,181)]
    return CubicSpline(t,np.log(fisher_prior_density(expit(t))),extrapolate=False)

def matched_weight(law,f,u):
    """Replace only the marginal Solar-angle incidence prior at x_JS."""
    mass=np.zeros_like(f)
    i=(f>=FMIN)&(f<FMAX)
    if not i.any():return mass
    if law==0:
        s=scale(u[i])
        a=JS/(np.sqrt(2.)*s);b=180./(np.sqrt(2.)*s)
        deriv=(2/np.sqrt(np.pi)*SPAN)*(a*np.exp(-a*a)-f[i]*b*np.exp(-b*b))/erf(b)
        mass[i]=deriv/(LOGF*f[i])
    else:
        y=np.exp(matched_spline()(logit(f[i])))
        outside=~np.isfinite(y)
        if outside.any():y[outside]=fisher_prior_density(f[i][outside],n=192)
        mass[i]=1./(y*LOGF*f[i])
    assert np.isfinite(mass).all() and (mass>=0).all()
    return mass

@dataclass(frozen=True)
class Spec:
    law: int=1
    slope: bool=True
    predictor: str='maximum'
    prior: str='shared'
    sd: float=1.
    trigger: float=0.   # log of the high-e inside/outside selection ratio
    matched: bool=False

    @property
    def solar(self):
        return float(predictors(SOLAR,self.predictor))

    @property
    def anchor(self):
        return self.solar if self.matched else .25

    @property
    def dim(self):
        return 1+2*self.law+int(self.slope)+2*int(self.prior not in ('uniform','beta13'))

    def base(self):
        return replace(self,slope=False)

    def transform(self,z):
        """Map iid N(0,1) variables to the native product prior."""
        assert z.shape[1]==self.dim
        p=np.clip(ndtr(z),1.e-15,1.-1.e-15)
        k=0
        if self.law:
            low=1.-np.sqrt(1.-p[:,0])
            high=low+(1.-low)*p[:,1]
            s=np.column_stack([low,high])
            k+=2
        else:s=np.empty((len(z),0))
        a=logit(p[:,k]);k+=1
        if self.slope:
            b=z[:,k]*self.sd
            k+=1
        else:b=np.zeros_like(a)
        if self.prior not in ('uniform','beta13'):
            v=np.sqrt(1.-p[:,k])
            w=np.column_stack([1.-v,v*p[:,k+1],v*(1.-p[:,k+1])])
            k+=2
        else:w=np.zeros((len(a),3))
        assert k==self.dim
        return Params(self,s,a,b,w)

@dataclass
class Params:
    model: Spec
    s: np.ndarray
    a: np.ndarray
    b: np.ndarray
    w: np.ndarray

    def __len__(self):return len(self.a)
    def sub(self,i):
        return Params(self.model,self.s[i],self.a[i],self.b[i],self.w[i])
    def latent(self,x):
        return expit(self.a[:,None]+self.b[:,None]*((np.atleast_1d(x)-self.model.anchor)/.20))

    def cdf(self,x,t):
        """Underlying relation for this model, before any hypothetical trigger."""
        f=self.latent(x)
        if not self.model.law:return half_cdf(t,scale(f))
        k=fisher_cdf(t,scale(self.s))
        return (1.-f)*k[:,0,None]+f*k[:,1,None]

    def correction(self):
        if not self.model.matched:return np.ones(len(self))
        f=self.cdf(self.model.solar,JS)[:,0]
        return matched_weight(self.model.law,f,expit(self.a))

    def selection(self,x):
        return np.expm1(self.model.trigger*np.clip((np.asarray(x)-.25)/.15,-1.,1.))

    def evaluate(self,bank):
        assert self.model.prior==bank.prior and self.model.predictor==bank.predictor
        if not self.model.slope and not self.model.trigger and bank.shape[0]>1:
            bank=bank.collapsed
        x=np.linspace(0,CAP,bank.shape[0])
        w=self.latent(x)
        if self.model.law:
            density=np.stack([1.-w,w],axis=-1)
            s=self.s
        else:
            density=np.ones(w.shape+(1,))
            s=w
        ratio=None
        if self.model.trigger:
            ratio=self.selection(x)
            density/=(1.+ratio*self.cdf(x,15.))[...,None]
        return bank.evaluate(self.model.law,s,self.w,density,ratio)

    def direct(self,e,t,g):
        """Independent draw-by-draw reference, used for numerical checks."""
        x=predictors(e,self.model.predictor).reshape(-1)
        ef=ecc_ratios(e,self.model.prior).reshape(len(x),-1)
        t=t.reshape(len(x),-1)
        g=g.reshape(t.shape)
        vals=[]
        fac=coeff(self.w,self.model.prior)
        for i in range(len(self)):
            v=expit(self.a[i]+self.b[i]*(x-self.model.anchor)/.20)[:,None]
            if self.model.law:
                a,b=scale(self.s[i])
                pdf=(1.-v)*fisher(t,a)+v*fisher(t,b)
            else:pdf=half(t,scale(v))
            if self.model.trigger:
                r=self.selection(x)
                F=self.sub(slice(i,i+1)).cdf(x,15.)
                pdf*=(1.+r[:,None]*(t<=15.*RAD))/(1.+F*r).T
            vals.append(np.mean((pdf*g).sum(-1)*(ef@fac[i])))
        return np.array(vals)
