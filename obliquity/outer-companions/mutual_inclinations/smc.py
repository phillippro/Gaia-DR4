"""Tempered sequential Monte Carlo with system-specific orbit likelihoods.

Two or more independent particle populations provide a numerical repeatability check.
No angle or RV information is used to fit the astrometry. All priors are unit-cube
transforms in astrometry.py. Uniform in log P, e, cos i, log mass and 3 angles.
"""
from astrometry import *
import argparse,sys,os
from scipy.special import logsumexp

def smc(model,seed,n=1024,steps=8,ess_goal=.62):
    assert n%2==0
    rng=np.random.default_rng(seed)
    u=rng.random((n,7));ll=model(u)
    parents=np.arange(n);t=0.;z=0.;stage=0;stats=[]
    # Randomly order systematic resampling. Transitions update half the points
    # conditional on the complementary half to keep DE proposals reversible.
    while t<1:
        def weights(dt):
            x=ll*dt;v=np.exp(x-x.max())
            return v/v.sum()
        def ess(dt):
            w=weights(dt)
            return 1./(w@w)
        if ess(1.-t)>ess_goal*n:tt=1.
        else:
            low=t;high=1.
            for i in range(24):
                mid=.5*(low+high)
                if ess(mid-t)<ess_goal*n:high=mid
                else:low=mid
            tt=low
        assert tt>t and stage<100
        z+=logsumexp((tt-t)*ll)-np.log(n)
        w=weights(tt-t)
        order=rng.permutation(n)
        ids=order[np.searchsorted(np.cumsum(w[order]),(np.arange(n)+rng.random())/n)]
        u=u[ids];ll=ll[ids];parents=parents[ids]
        t=tt;stage+=1
        nr=steps if t<1 else 2*steps
        accept=0;h=n//2
        for k in range(nr):
            perm=rng.permutation(n)
            for ix,rest in [(perm[:h],perm[h:]),(perm[h:],perm[:h])]:
                # random differences and componentwise moves, including some long steps
                j=rng.integers(0,h,h);j2=(j+rng.integers(1,h,h))%h
                diff=u[rest[j]]-u[rest[j2]]
                diff[:,4:]-=np.rint(diff[:,4:])
                gamma=rng.choice(np.array([.14,.32,.60,.80,1.]),size=h,p=[.1,.2,.35,.2,.15])
                perturb=gamma[:,None]*diff+1.e-5*rng.standard_normal((h,7))
                # Random-coordinate symmetric random walk
                loc=rng.random(h)<.28
                jj=rng.integers(0,7,loc.sum());perturb[loc]=0
                perturb[loc,jj]=rng.standard_normal(loc.sum())*np.exp(rng.uniform(-6,-.8,loc.sum()))
                v=u[ix]+perturb
                v[:,4:]%=1.
                valid=((v[:,:4]>=0)&(v[:,:4]<=1)).all(axis=1)
                sel=ix[valid];vx=v[valid];new=model(vx)
                ok=t*(new-ll[sel])>np.log(rng.random(len(sel)))
                ll[sel[ok]]=new[ok];u[sel[ok]]=vx[ok];accept+=ok.sum()
        stats.append([t,accept/(nr*n),len(np.unique(parents)),ll.max(),np.median(ll)])
    return u,ll,z,np.array(stats)
def path(h,key,j):
    return P_DIR/(h.replace(' ','_')+'_'+key+'_'+str(j)+'.npz')
def fit(h,r,s,o,j,n,steps,rho,key,seed):
    f=path(h,key,j)
    if f.is_file() and os.environ.get('REFIT')!='1':
        with np.load(f) as x:
            assert int(x['seed'])==seed and len(x['chain'])==n and int(x['steps'])==steps
            assert str(x['source_id'])==r['source_id'] and abs(float(x['rho'])-rho)<1.e-10
            assert np.allclose(Orbit(s,o,rho).conf,x['conf'],rtol=1.e-9,atol=1.e-9)
        return
    t0=time.time()
    model=Orbit(s,o,rho)
    other=Orbit(s,o,.25 if not rho else 0.)
    u,ll,z,history=smc(model,seed=seed,n=n,steps=steps)
    alt=other(u)
    pos=model.convert(u)
    per,e,co,m=pos.T[:4]
    inc=np.rad2deg(np.arccos(abs(co)))
    diff=amin(inc,r['in_i'])
    print(h,j,len(history),round(time.time()-t0,1),'logZ',round(z,3),'anc',int(history[-1,2]),'acc',round(history[-1,1],2),
          'p M<13',round(np.mean(m<13),3),'P, i, delta',*(round(v,2) for v in np.median([per,inc,diff],axis=1)),flush=True)
    np.savez_compressed(f,source_id=r['source_id'],chain=pos,unit=u,steps=steps,rho=rho,
        loglike=ll,otherlike=alt,logz=z,history=history,seed=seed,conf=model.conf)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=1024)
    p.add_argument('--steps',type=int,default=8)
    p.add_argument('--rho',type=float,default=0.)
    p.add_argument('--key',default='fit')
    p.add_argument('--rounds',type=int,default=2)
    p.add_argument('--hosts',nargs='*',default=[])
    args=p.parse_args()
    for i,(h,r,s,o,prof,x) in enumerate(model_inputs()):
        if args.hosts:
            if h not in args.hosts:continue
        elif not r['was_primary']:continue
        for j in range(args.rounds):
            fit(h,r,s,o,j,args.n,args.steps,args.rho,args.key,592027+i*100+j+int(1000000*args.rho)+args.n)
if __name__=='__main__':main()
