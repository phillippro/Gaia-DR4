"""Independent Ba–Bb fits for data deletion and plate-scale diagnostics.
'Omit' removes both February 2024 pairs *before* sampling. 'Scale' instead
retains all measurements and allows an unknown common conversion from
angular separation to fringe phase, uniform from 0.99 to 1.01. This broad
range is an explicit stress test, not a calibration measurement.
"""
from phase_checks import *
def evaluate(vel,f,j,common,shared,retain=None):
    if retain is None:return rv_ll(vel,f,j,common,shared)
    p=vel[:,None]*np.array([-f,1.-f])+np.broadcast_to(common,(len(vel),))[:,None]
    z=rv_y[retain]-p[retain];inv=1./(rv_e[retain]**2+j*j)
    v=inv/(1.+shared**2*inv.sum(1)[:,None])
    y=z-np.sum(z*v)/np.sum(v)
    q=np.sum(inv*y*y)-np.sum(shared**2*np.sum(inv*y,1)**2/(1.+shared**2*inv.sum(1)))
    log=-np.log(inv).sum()+np.log1p(shared**2*inv.sum(1)).sum()+np.log(v.sum())
    return -.5*(q+log)
class Sensitivity(Phase):
    def __init__(self,kind):
        super().__init__('shared' if kind.endswith('shared') else 'base')
        self.kind=kind
        self.retain=tr>=60370. if kind.startswith('omit') else None
        if self.retain is not None:assert sum(self.retain)==5
        self.plate=kind.startswith('scale')
        if self.plate:
            self.dim+=1;self.names.append('scale')
            self.lo=np.r_[self.lo,.99];self.scale=np.r_[self.scale,.02]
            self.init=np.r_[self.init,1.]
    def cparg(self,x,xy):
        return super().cparg(x,xy/x[-1] if self.plate else xy)
    def components(self,x,xy,vel,common=0.):
        sky=self.cp(self.cparg(x,xy),x[9])
        return sky,evaluate(vel,x[7],x[10],common,self.shared,self.retain)
def validate():
    from pair_exact import Pair
    from scipy.special import roots_legendre
    exact()
    for suffix in ['','_shared']:
        u=Sensitivity('omit'+suffix)
        s=Sensitivity('scale'+suffix)
        t=Phase('base' if suffix=='' else 'shared')
        x=t.init;assert np.isclose(s.function(s.init),t.function(x))
        v=orbit(x,tr)[:,2];v0=np.arange(7)*100.
        r=Pair(u.shared,26,u.retain)
        y,w=roots_legendre(128)
        val=logsumexp([evaluate(v,.45+.15*f,j,v0,u.shared,u.retain)+a+np.log(p*.5)
               for f,p in zip(y,w) for a,j in zip(r.logw,r.jitter)])
        np.testing.assert_allclose(val,r.solve(v,v0)[0],atol=1.e-7)
        print(u.kind,u.function(x),s.function(s.init),val,flush=True)
def run(i,live=560):
    exact()
    kind=['omit','omit_shared','scale','scale_shared'][i%4]
    p=Sensitivity(kind)
    seed=4870331+i;task=31+i
    tag=kind+'_%02d'%task
    rng=np.random.default_rng(seed)
    t0=time.time()
    def status(r,n,c,**kw):
        if n and n%2000==0:print(tag,n,c,round(r.logz,2),round(r.delta_logz,2),round(time.time()-t0,1),flush=True)
    alg=['rwalk','rslice'][i//4]
    s=dynesty.NestedSampler(p.function,p.transform,p.dim,nlive=live,sample=alg,bound='multi',rstate=rng,walks=48,slices=6)
    s.run_nested(dlogz=.07,print_func=status)
    r=s.results
    info=dict(variant=kind,task=task,live=live,alg=alg,seed=seed,lnZ=r.logz[-1],lnZe=r.logzerr[-1],maxlogl=r.logl.max(),ncall=r.ncall.sum(),time=time.time()-t0)
    print(info,flush=True)
    store(tag,p,r.samples,r.logwt,r.logl,info)
if __name__=='__main__':
    if sys.argv[1]=='test':validate()
    else:run(int(sys.argv[1]))
