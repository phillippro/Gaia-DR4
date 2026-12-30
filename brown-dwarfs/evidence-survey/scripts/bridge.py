"""Independent adaptive annealed SMC check of the nested integrals.

The absolute reference measure is the unit cube, including the orbit proposal
Jacobian. Work in normal quantiles. pCN refreshes preserve the base measure.
Differential-evolution moves condition on a fixed other half and include the
normal reference density in the acceptance ratio.
"""
from sample import *
from scipy.special import ndtr
def eff(log):
    a=np.exp(log-np.max(log));return a.sum()**2/(len(a)*(a@a))
def stratified(lw,rng):
    w=np.exp(lw-logsumexp(lw));n=len(w)
    # Randomize parent order before stratifying to avoid family clustering.
    ix=rng.permutation(n)
    f=np.cumsum(w[ix]);f[-1]=1.
    return ix[np.searchsorted(f,(np.arange(n)+rng.random(n))/n)]
def anneal(target,rng,n,nmove,echo=True):
    start=time.time()
    Z=rng.standard_normal((n,target.dim));L=target.batch(ndtr(Z))
    calls=n
    live=np.isfinite(L);logz=np.log(live.mean())
    # Conditional on valid physical parameters. Replace failed particles by rejection.
    while not live.all():
        Z[~live]=rng.standard_normal(((~live).sum(),target.dim))
        calls+=(~live).sum();L[~live]=target.batch(ndtr(Z[~live]))
        live=np.isfinite(L)
    ancestry=np.arange(n)
    beta=0.;hist=[];startstep=time.time()
    groups=[np.arange(target.dim),np.arange(target.n),np.arange(target.q,target.dim)]
    groups.extend([np.arange(i,i+7) for i in range(target.n,target.q,7)])
    # Each group is updated at least once per temperature and more often near the posterior.
    scales=np.ones(len(groups));large=.5
    for step in range(150):
        if beta>=1.:break
        nextbeta=1.
        if eff(L*(1.-beta))<.72:
            lo=beta;hi=1.
            for _ in range(55):
                p=(lo+hi)*.5
                if eff(L*(p-beta))<.72:hi=p
                else:lo=p
            nextbeta=lo
        lw=L*(nextbeta-beta);z=logsumexp(lw)-np.log(n)
        logz+=z
        parents=stratified(lw,rng)
        Z=Z[parents];L=L[parents];ancestry=ancestry[parents];beta=nextbeta
        rates=np.zeros((len(groups),2))
        nm=max(len(groups)*2,int(nmove*(.5+.5*np.sqrt(beta))))
        order=np.concatenate([rng.permutation(len(groups)) for _ in range(nm//len(groups)+1)])[:nm]
        for j,b in enumerate(order):
            inds=groups[b];k=len(inds)
            if j%3==1 and b>0:
                # A pCN block move including occasional independent extra-orbit proposals.
                f=min(.95,scales[b]*1.5/np.sqrt(k))
                if b>=3 and rng.random()<.45:f=1.
                Y=Z.copy();Y[:,inds]=np.sqrt(1.-f*f)*Z[:,inds]+f*rng.normal(size=(n,k))
                LY=target.batch(ndtr(Y));calls+=n
                ok=np.log(rng.random(n))<beta*(LY-L)
                Z[ok]=Y[ok];L[ok]=LY[ok]
                rates[b]+=[ok.sum(),n]
            else:
                half=n//2
                ii=rng.permutation(n)
                for update,other in [(ii[:half],ii[half:]),(ii[half:],ii[:half])]:
                    a=rng.integers(len(other),size=len(update))
                    c=(a+rng.integers(1,len(other),size=len(update)))%len(other)
                    d=Z[np.ix_(other[a],inds)]-Z[np.ix_(other[c],inds)]
                    Y=Z[update].copy()
                    g=(2.38/np.sqrt(2.*k))*scales[b]*rng.uniform(.75,1.1)
                    Y[:,inds]+=g*d+.0008*rng.normal(size=d.shape)
                    LY=target.batch(ndtr(Y));calls+=len(update)
                    penalty=-.5*(np.einsum('ij,ij->i',Y,Y)-np.einsum('ij,ij->i',Z[update],Z[update]))
                    ok=np.log(rng.random(len(update)))<beta*(LY-L[update])+penalty
                    Z[update[ok]]=Y[ok];L[update[ok]]=LY[ok]
                    rates[b]+=[ok.sum(),len(update)]
        fraction=rates[:,0]/rates[:,1]
        scales=np.clip(scales*np.exp(.65*(fraction-.29)),.18,1.45)
        nfamily=np.unique(ancestry).size
        hist.append([beta,z,logz,L.mean(),L.std(),nfamily,*fraction])
        if echo and (time.time()-startstep>45. or step==0 or beta>=1.):
            print(step,round(beta,6),round(logz,4),nfamily,np.round(fraction,3),int(time.time()-start),flush=True);startstep=time.time()
    if beta<1.:raise RuntimeError('annealing failed')
    return Z,L,logz,np.array(hist),int(calls)
def selftest():
    class Gaussian:
        dim=5;n=3;q=3
        def batch(self,U):return -.5*np.sum(((U-.5)/.115)**2,axis=1)
    val=5.*np.log((2*np.pi)**.5*.115*(2*ndtr(.5/.115)-1))
    v=[anneal(Gaussian(),np.random.default_rng(i+333),2048,18,False)[2] for i in range(3)]
    print('SMC analytic',val,v,flush=True)
    assert max(abs(np.array(v)-val))<.18
def run(i,batch=0,n=4096,moves=30):
    start=time.time();k=IDS[i%6];j=(i//6)%5;h=HOSTS[j]
    seed=221701+i+batch*1000
    m=Model(k);target=Posterior(m,h,scale=.96)
    if i==0:selftest()
    z,ll,logz,history,calls=anneal(target,np.random.default_rng(seed),n,moves)
    d=D/'outputs'/'bridge';d.mkdir(exist_ok=True,parents=True)
    base=d/(f'{k}_M{j}_{seed}')
    U=ndtr(z);L,X=target.batch(U,True)
    assert np.allclose(ll,L)
    _,M=m.batch(X,h)
    info=dict(hd=k,model=j,host=h,method='annealed_smc',seed=seed,logz=float(logz),err=0.,
        ncall=calls,niter=len(history),particles=n,moves=moves,elapsed_s=time.time()-start,ancestors=int(history[-1,5]),
        job=os.getenv('SLURM_ARRAY_JOB_ID','local'),task=i,ndim=target.dim)
    save(base.with_suffix('.npz'),x=X,meta=M,lw=-np.log(n)*np.ones(n),history=history,chart=target.chart,u=U,logl=L)
    jsonsave(base.with_suffix('.json'),info)
    print('DONE',info,flush=True)
if __name__=='__main__':
    import sys
    run(*[int(q) for q in sys.argv[1:]])

