"""Screen a union of stellar frequencies by guaranteed outer bounds."""
import numpy as np
import time
import circle_host as c
import host_linear as l
def search(B,r,V,star,grid,n,split,task,name,p,job):
    started=time.perf_counter()
    # Precompute the small, sufficient systems, ordered by a rigorous outer
    # bound with the A matrix left completely unconstrained.
    packs=[]
    for j in range(0,len(grid),96):
        Z=V@star(grid[j:j+96])
        packs.append(c.compress(B,r,Z))
    params=[np.concatenate(q) for q in zip(*packs)]
    del packs
    def record(j):return tuple(a[j]for a in params)
    un=params[-2];cov=params[-1]
    vals=c.axis(un)+np.sqrt(c.CUT*np.linalg.eigvalsh(cov)[:,-1])
    bound=np.empty_like(vals)
    for j in range(0,len(vals),1800):
        sl=slice(j,j+1800)
        bound[sl]=np.minimum(vals[sl],c.top(un[sl],cov[sl],10,c.CUT))
    baseline,_=l.fixed(B,r,1.)
    assert baseline['rank']==4
    best=0.;maxupper=0.;free=0.;freelow=0.;qa=calls=0
    examples=[]
    method=c.split_bound if split else c.certify
    for j in np.argsort(-bound):
        if bound[j]<best:break
        q=record(j)
        # Keep a separate two-sided bracket under precisely the same
        # statistic with the stellar coefficients unconstrained.
        U=cov[j];mu=un[j]
        if bound[j]>freelow:
            top=c.top(mu,U,64,c.CUT)[0]
            _,xt=c.strongest(mu,U,c.CUT,64)
            freelow=max(freelow,c.axis(xt))
            if top>free:free,free_period=top,grid[j]
        if c.top(mu,U,16,c.CUT)[0]<best:continue
        z,A,mn=method(q,n=n,maxit=14 if n>32 else 8,prune=best,strong=task in (20,21))
        qa+=1;calls+=z['calls']
        cap=min(bound[j],z['upper'])
        if cap>maxupper:maxupper,high_period=cap,grid[j]
        if z['lower']>best:
            best=z['lower'];anchor=j;aa=A;bb=mn
        if qa<5 or cap>=best:
            examples.append(dict(job=job,task=task,hd=name,B=p,A=grid[j],**z))
        if qa%500==0:print(job,qa,best,maxupper,time.perf_counter()-started,flush=True)
    assert 0<best<=maxupper+1.e-7 and maxupper<=free*1.004,(best,maxupper,free)
    assert freelow<=free+1.e-7
    return (aa,bb,best,maxupper,grid[anchor],high_period,free,freelow,free_period,
            calls,qa,baseline,examples)
