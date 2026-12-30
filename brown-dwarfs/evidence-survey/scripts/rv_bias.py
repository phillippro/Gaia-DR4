"""What precision still works with a bounded error in D?
Check the published values by default, regenerate with --write.
Only the fixed four-visit B velocity test is considered here.
"""
from functools import lru_cache
from host_summary import H,R,read,table
from scipy.special import ndtr
from scipy.optimize import brentq
import numpy as np
import math,sys
def split(name):
    return [r for r in read(R/('rv_short_'+name+'.csv')) if r['name']=='split']
def build(write=False):
    w=np.zeros(11)
    for v in split('dates'):w[int(v['visit'])-1]=float(v['coefficient'])
    design,=split('designs')
    mu=np.array([float(design['case'+k])for k in ('21','24','47','49')])
    null=[]
    for i in range(8):
        with np.load(H/f'rv_run_{i}.npz',allow_pickle=False)as f:
            null.append(np.sum(f['direct']*w,axis=1))
    null=np.stack(null)
    train=null[[0,1,4,5]];test=null[[2,3,6,7]]
    assert np.isfinite(null).all() and null.shape==(8,2048)
    @lru_cache(None)
    def limits(sig):
        width=sig*math.sqrt(sum(x*x for x in w))
        bounds=[]
        for direction in (-1,1):
            # Invert the largest of the four one-sided tails directly.
            def target(z):
                return np.amax(ndtr(direction*(train-z)/width).mean(axis=1))-.005
            bounds.append(brentq(target,-8000,8000))
        return (*bounds,width)
    def metrics(sig,bias,protect,include=False):
        L,U,width=limits(sig)
        if protect:L-=bias;U+=bias
        def outside(x):return ndtr((L-x)/width)+ndtr((x-U)/width)
        # Each case has least power when its mean is closest to the
        # midpoint. The nuisance bias can be either sign.
        near=np.clip(.5*(L+U),mu-bias,mu+bias)
        power=float(np.min(outside(near)))
        if not include:return power
        # On this tabulated grid each validation mean stays between the
        # boundaries for every allowed shift. Thus each two-tail sum is
        # convex in the bias and a common-shift maximum is at an endpoint.
        assert np.min(test)-bias>L and np.max(test)+bias<U
        fp=max(float(np.max(outside(test+s).mean(1))) for s in (-bias,bias))
        for s in np.linspace(-bias,bias,7):
            assert np.max(outside(test+s).mean(1))<=fp+1.e-12
            assert min(outside(mu+s))>=power-1.e-12
        return fp,power,L,U
    for r in split('power'):
        row=metrics(float(r['sigma']),0.,False,True)
        np.testing.assert_allclose(row,[float(r[k]) for k in ['test','least','L','U']],rtol=1.e-10,atol=1.e-10)
    out=[];crossings=[]
    for b in (0.,25.,50.,75.,100.,150.,200.,250.):
        def root(sig):return metrics(sig,b,True)-.90
        sigma=brentq(root,40.,200.,xtol=1.e-9)
        assert root(sigma-.001)>0>root(sigma+.001)
        fp,least,L,U=metrics(sigma,b,True,True)
        crossings.append(dict(bias=b,sigma90=sigma,L=L,U=U,worst_test=fp,least=least))
        print('bias',b,'per-visit error at 90%',sigma,'worst validation',fp,flush=True)
        for sig in (100.,125.,150.,200.):
            orig=metrics(sig,0.,False,True)
            raw=metrics(sig,b,False,True)
            adjusted=metrics(sig,b,True,True)
            assert adjusted[0]<=orig[0]+1.e-12 and adjusted[1]<=raw[1]+1.e-12
            out.append(dict(bias=b,sigma=sig,raw_test=raw[0],raw_least=raw[1],
                L=adjusted[2],U=adjusted[3],protected_test=adjusted[0],protected_least=adjusted[1]))
    assert all(a['sigma90']>b['sigma90'] for a,b in zip(crossings,crossings[1:]))
    table('rv_short_bias',out,write)
    table('rv_short_precision',crossings,write)
if __name__=='__main__':build('--write' in sys.argv)
