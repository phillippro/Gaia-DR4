"""Shared Bennett estimate for normalized prior subregions."""
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq

def ess(w):return w.sum()**2/(w@w)
def overlap(adj,y,w):
    # x is uniform over draws at the smaller end, including rejections.
    # We keep the original nested weights at the larger end.
    def f(t):return expit(adj-t).mean()-np.dot(w,expit(t-y))
    if f(-350.)<=0. or f(350.)>=0.:return {}
    s=brentq(f,-350.,350.,xtol=1.e-10)
    a,b=expit(adj-s),w*expit(s-y)
    assert abs(a.mean()-b.sum())<1.e-8
    return dict(ln_joint=s,overlap=2.*a.mean(),eff_fwd=ess(a),eff_rev=ess(b),
                high_fwd=a.max()/a.sum(),high_rev=b.max()/b.sum())

def one(c,fwd,small_i,rev,weight,cut,use):
    f=np.where(cut,fwd,-np.inf)
    ok=float(weight[use].sum())
    r=dict(post=ok,nrev=use.sum(),npositive=np.isfinite(f).sum())
    if ok<=0.:return r
    w=weight[use]/ok
    r['ess_posterior']=ess(w)
    if c is None or not np.isfinite(f).any():return r
    assert 0.<c<=1.+1.e-10 and not np.isnan(rev).any()
    z=overlap(f,rev[use],w)
    if not z:return r
    # Repeated base draws share the same wide and nuisance coordinates.
    # Count distinct parents as an additional lower bound on mixing.
    a=expit(f-z['ln_joint'])
    u=np.bincount(small_i,weights=a)
    r.update(z,lnBF=z['ln_joint']-np.log(c),eff_parent=ess(u),high_parent=u.max()/u.sum())
    halves=[overlap(q,rev[use],w) for q in np.split(f,2)]
    if all(halves):r.update(half=abs(halves[1]['ln_joint']-halves[0]['ln_joint']))
    return r

def validate():
    # Two analytic changes of measure. Only 60% of the angular proposal
    # covers allowed physical fractions. A likelihood 1+x on 0 < x < 1
    # integrates to 1.5 and is deliberately nonuniform.
    for n in (10000,40000):
        x=(np.arange(n)+.5)/(.60*n)
        y=x[x<1]
        v=np.where(x<1,np.log((1.+x)/.60),-np.inf)
        w=1.+y;w/=w.sum()
        for l,h in [(0.,1.),(0.,.5),(.20,.25),(.75,1.)]:
            r=one(h-l,v,np.arange(n),v[x<1],w,(x>=l)&(x<h),(y>=l)&(y<h))
            np.testing.assert_allclose(np.exp(r['lnBF']),1.+.5*(h+l),atol=1.e-9,rtol=0)
            np.testing.assert_allclose(r['post'],(h-l)*(1.+.5*(h+l))/1.5,atol=1.e-11)
    # The empty region must not be interpreted as a measured zero BF.
    assert 'lnBF' not in one(1.,v,np.arange(n),v[x<1],w,x<0,y<0)

