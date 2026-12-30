"""Gl 229. Oversample the low-mass tail of the wide posterior.

The strictly positive function T is a proposal multiplier only. The current
wide data and noise model are unmodified. Later divide out the pointwise
T in every evidence integral for either physical hypothesis. The null needs
mass draws far below the wide mean, an instability of the original estimator.
"""
from gl_anchors import Anchors, sample, K, Model, HOSTS, np, logsumexp, subset
import sys
import draws
import ctypes as ct
def tilt(m):
    return np.logaddexp(0.,np.log(7200.)-.5*((m-67.45)/.881)**2)
class Tilt(Anchors):
    testing=False
    def __init__(self,m,*args,**kwargs):
        super().__init__(m,*args,**kwargs)
        assert m.k==K and m.nw==9 and self.h in ('','A')
    def batch(self,u,ret=False):
        y,x=super().batch(u,True)
        if not self.testing:
            ok=np.isfinite(y)
            y[ok]+=tilt(x[ok,7])
        return (y,x) if ret else y
    def __call__(self,u):
        if self.testing:return super().__call__(u)
        # Anchors.adjust is the identity for the two proposals used here.
        assert not self.gap and self.loc<0
        p=self.fixed.copy()
        p[:self.n]=u[:self.n]
        if self.h:p[self.n:self.q]=self.zero+self.span*u[self.n:self.q]
        p[self.locs]*=np.exp(self.ratio*u[self.q:self.q+len(self.ns)])
        assert self.nshift==0
        p[self.q+3]=.90*u[self.q+self.ns.index(3)]
        y=ct.c_double();x=np.zeros_like(p)
        sample.lib.evaluate(self.prop,1,len(p),self.q,p.ctypes.data,self.code,self.s,ct.byref(y),x.ctypes.data)
        return -np.inf if y.value<=-1.e90 else y.value+tilt(x[7])
    def verify(self,n=16,rng=None):
        self.testing=True
        err=super().verify(n,rng)
        u=np.random.default_rng(91893).uniform(.24,.76,(150,self.dim))
        y,x=self.batch(u,True);ok=np.isfinite(y)
        self.testing=False
        a,b=self.batch(u,True)
        np.testing.assert_allclose(a,[self(t) for t in u],rtol=1.e-11,atol=1.e-9)
        np.testing.assert_array_equal(x,b)
        assert ok.sum()>10
        _,M=self.m.batch(b[ok],self.h)
        np.testing.assert_allclose(M[:,5],b[ok,7],rtol=1.e-10)
        np.testing.assert_allclose(a[ok]-y[ok],tilt(M[:,5]),rtol=1.e-9,atol=1.e-10)
        return err
def folder(rep):return 'gl_low_mass_%02d'%rep
def recover(j,rep,test=False):
    (path,info),=draws.list_results(K,j,[folder(rep)])
    assert info['preset']==('c_none_main' if j else 'none_none_main')
    with np.load(path) as d:
        x=d['x'];m=d['meta'];w=d['lw'];z=info['logz']
    w-=logsumexp(w)
    assert np.max(abs(m[:,5]-x[:,7]))<1.e-10
    t=tilt(m[:,5])
    g=logsumexp(w-t)
    raw=np.exp(w-t-g);proposal=np.exp(w)
    # Both routes to the restored integral must agree even in the tail.
    for a in (np.zeros_like(t),-.5*((m[:,5]-67.38)/.82)**2,-.5*((m[:,5]-69.78)/.93)**2):
        np.testing.assert_allclose(np.sum(raw*np.exp(a)),np.exp(w)@np.exp(a-t-g),rtol=1.e-11)
    if test:
        row=dict(j=j,rep=rep,seed=info['seed'],ntot=len(x),chart_err=info['jacobian_error'],
                 proposal_Z=z,correction=g,base_Z=z+g,nominal_error=info['err'],elapsed=info['elapsed_s'])
        for k,p in [('restored',raw),('proposal',proposal)]:
            for suffix,q in zip(['16','50','84'],draws.quant(m[:,5],p,[.16,.50,.84])):row[k+'_mass'+suffix]=q
            row[k+'_ess']=1./(p@p);row[k+'_below70']=p@(m[:,5]<70.)
        draws.write('gl_tilt_%d_%d'%(j,rep),[row])
        print(row,flush=True)
    return x,m,raw,proposal,z+g,g
def run(idx,live):
    rep,j=divmod(idx,2);tag='c_none_main' if j else 'none_none_main'
    if not live:
        print('check',j,Tilt(Model(K),HOSTS[j],1.,tag).verify(),flush=True);return
    sample.Posterior=Tilt
    sample.run(K,j,3120841+idx,live,'rwalk' if rep%2==0 else 'rslice',
             [.99,1.03,.95,1.05][rep%4],tag,None,folder(rep),.050,88+rep*3,data=subset('all'))
    recover(j,rep,True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

