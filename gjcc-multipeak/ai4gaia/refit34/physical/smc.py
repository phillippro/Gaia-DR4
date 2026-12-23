"""Independent likelihood-tempered SMC. Differential proposals update half the population
conditional on the other half; wrap unit-cube boundaries for proposal symmetry."""
from model import *
import model as definitions
from scipy.optimize import brentq
from time import time
import sys
def smc(star,k,light,seed,n=2048,steps=12,case='base'):
    start=time();rng=np.random.default_rng(seed);mod=Model(star,k,light,uncorr=(case=='directzero'),rho=0. if case=='directrho' else .25)
    if case=='free':mod.setup_rv('free')
    if case=='broad':mod.setup_rv('broad')
    def target(u):
        h,i,o=mod.calc(u)
        lw=mod(u)
        if case=='rvflux':
            # blended velocities follow the optical photocentre as an extreme test
            ok=lw>-1.e10
            m=h[ok];el=tuple(x[ok] for x in o)
            al,v=mod.motion(u[ok]);vel=v*(1.-beta(el[1],star)*(m+el[1])/el[1])[:,None]
            lw[ok]=mod.astro(al)[0]+logsumexp(mod.spec(vel),axis=1)
        return lw
    if case.startswith('direct'):
        M0[star]=(.95,.20) if case=='directlow' else MS[star]
        definitions.INNER_MIN=.03 if case=='direct30' else .005
        if case=='directrvs':mod.setup_rv(skip=mod.ins!='GaiaRVS')
        if 'free' in case:mod.setup_rv('free')
    x=rng.random((n,mod.ndim));l=target(x)
    z=0.;level=0.;calls=n;cnt=0
    d=mod.ndim
    while level<1:
        def fun(t):
            a=t*(l-l.max())
            return 2*logsumexp(a)-logsumexp(2*a)-np.log(.62*n)
        delta=1-level
        if (l<-1.e10).any():
            keep=l>-1.e10
            w=keep/keep.sum();z+=np.log(keep.mean())
        else:
            if fun(delta)<0:delta=brentq(fun,0,delta,xtol=1.e-12)
            level=min(1.,level+delta)
            z+=logsumexp(l*delta)-np.log(n);w=np.exp(l*delta-logsumexp(l*delta))
        idx=np.searchsorted(w.cumsum()/w.sum(),(rng.random()+np.arange(n))/n)
        idx=rng.permutation(idx)
        x=x[idx];l=l[idx];accept=0
        for j in range(steps):
            for ia,ib in [(slice(None,n//2),slice(n//2,None)),(slice(n//2,None),slice(None,n//2))]:
                a=x[ia];b=x[ib];n0=len(b)
                p=rng.integers(n0,size=n0);q=(p+rng.integers(1,n0,size=n0))%n0
                mask=rng.uniform(size=a.shape)<rng.choice([.16,.45,.9,1.],(n0,1))
                mask[np.arange(n0),rng.integers(d,size=n0)]=True
                width=rng.uniform(.46,1.18,(n0,1))*2.38/np.sqrt(2*mask.sum(axis=1)[:,None])
                proposed=(a+mask*(width*(b[p]-b[q])+rng.normal(0,.0007,a.shape)))%1.
                ld=target(proposed);calls+=n0
                take=(ld>-1.e10)&(np.log(rng.random(n0))<(ld-l[ia])*level)
                a[take]=proposed[take];l[ia][take]=ld[take];accept+=take.sum()
        cnt+=1
        print(cnt,round(level,6),round(z,3),round(l.max(),3),round(accept/(n*steps),3),int(time()-start),flush=True)
        if cnt>90:raise RuntimeError
    lab=f'{star}{k}_{light}_{seed}' if case=='base' else f'{case}_{star}{k}_{light}_{seed}'
    np.savez_compressed('runs/'+lab+'.npz',u=x,lw=np.full(n,-np.log(n)),ll=l,z=z,ess=n,nlive=n,ncall=calls)
if __name__=='__main__':
    s,k,l,j,n,h,c=sys.argv[1:];smc(int(s),k,l,int(j),int(n),int(h),c)
