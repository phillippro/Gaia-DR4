"""Repeat the targeted physical fit using one velocity extraction at a time.
In each case sample offsets and control coefficients conditional on the orbit.
Reweight with exact wide orbit trends on the same dates. Avoid adding reductions.
"""
from restricted import *
import os
import evidence as ev
import projection as pr
def tests():
    return [(s,m) for s in ['pub23','pub21','refined','external0.9'] for m in ['offset','BERV',('annual' if s=='pub23' else 'atmos')]]
def rvdraws(kind,d,A,seed,rng,n,power):
    t,y,e=d[:3];time=t+2460230.-T[0]
    if kind=='null':power=14
    u=qmc.Sobol(4,seed=seed,scramble=True).random_base2(power)
    a,lj=proposal(u[:,0],[150.,164.,180.,200.],[.10,.80,.10])
    j=200.*u[:,3]**2
    if kind=='null':a[:]=0.;lj[:]=0.
    ecc=u[:,1]*.6 if kind=='E' else a*0.
    phase=u[:,2] if kind=='E' else a*0.
    p=np.c_[a,a*0.,ecc,phase,j]
    W=np.empty(len(p));lw=lj+np.log(2.*u[:,3])
    def X(x):
        B=np.broadcast_to(A,(len(x),*A.shape))
        return np.concatenate([rvdesign(time,x,kind),B],axis=2)
    for st in range(0,len(p),2048):
        sl=slice(st,st+2048);M=X(p[sl]);val=like(y,e,j[sl],M)
        if not st:
            np.testing.assert_allclose(val[0],ev.direct(y,e,j[0],M[0]),atol=2.e-7)
        W[sl]=val+lw[sl]
    w=np.exp(W-logsumexp(W))
    ids=rng.choice(len(w),size=n,p=w)
    p=p[ids];g=np.zeros((n,4));v=np.broadcast_to(y,(n,len(y))).copy()
    k=2 if kind=='E' else 0
    for st in range(0,n,2048):
        sl=slice(st,st+2048);M=X(p[sl])
        if not M.shape[-1]:continue
        _,C,c,_,_,_=like(y,e,p[sl,4],M,True)
        r=np.linalg.solve(C.transpose(0,2,1),(c+rng.normal(size=c.shape))[...,None])[...,0]
        if k:g[sl,:2]=r[:,:2]*250.
        if A.shape[1]:v[sl]-=r[:,k:]@A.T
    return p,g,v,logsumexp(W)-np.log(len(W)),1./(w@w),float(np.max(w))
def trial_alt(i,power=19,size=17):
    rep,idx=divmod(i,len(tests()));name,mode=tests()[idx];d=ev.data(name)
    N=ev.nuisance(name,mode,d)
    tt=d[0]+2460230.;sigma=d[2]
    if name=='pub23':
        np.testing.assert_allclose(tt,T);np.testing.assert_allclose(sigma,S)
    n=2**size;seed=372914+i;out=[];stats=[]
    rng=np.random.default_rng(seed)
    obs=np.array([float(r['bjd']) for r in read('schedule') if r['plan']=='immediate4' and r['model']=='E'])
    assert len(obs)==4
    for kind in ('null','E'):
        X,g,v,rvz,rvess,mx=rvdraws(kind,d,N,seed,rng,n,power)
        if i==0 and kind=='E':assert np.allclose(v,V)
        u=qmc.Sobol(11,seed=seed+62000,scramble=True).random_base2(size)
        cap=np.sqrt(np.maximum(0.,1.-(11.*efrac(X,g,31.+8.*ndtri(u[:,1]),kind))**2))
        norm=prior_norm(kind,False,rep)
        u[:,9]=.5+(u[:,9]-.5)*cap
        jac=np.log(np.maximum(1.e-300,cap))-np.log(norm)
        scores=[];data0=[];table=[];keep=[]
        for case,weight in zip(setups2()[:4],[.81,.09,.09,.01]):
            z=pr.data(case);lw=[];mat=[];ix=[]
            for low in range(0,n,2048):
                sl=slice(low,low+2048)
                z['rv_frame']=(tt,v[sl],sigma)
                b,c,par,a=weights(z,u[sl],(X[sl],g[sl]),kind,low==0)
                if i==0 and low==0:
                    del z['rv_frame']
                    b0,c0,par0,a0=weights(z,u[sl],(X[sl],g[sl]),kind)
                    np.testing.assert_allclose(b,b0);np.testing.assert_allclose(c,c0)
                    np.testing.assert_allclose(par,par0);np.testing.assert_array_equal(a,a0)
                lw.append(b+c+jac[low+a]);mat.append(par);ix.append(low+a)
            lw=np.concatenate(lw)+np.log(weight);scores.append(lw);table.append(np.vstack(mat));keep.append(np.concatenate(ix))
            data0.append(logsumexp(lw)-np.log(n));print(name,mode,kind,case[0],data0[-1],flush=True)
        allw=np.concatenate(scores);logtot=logsumexp(allw)
        w=np.exp(allw-logtot);extra=logtot-np.log(n);z1=rvz+extra
        frac=np.exp(np.array(data0)-extra);assert np.isclose(frac.sum(),1.)
        row=dict(i=i,rep=rep,seed=seed,series=name,control=mode,kind=kind,n_rv=len(tt),nuisance=N.shape[1],rv_logz=rvz,
            rv_ess=rvess,rv_peak=mx,astro_logz=extra,logz=z1,ess=1./(w@w),largest=max(w),paired=frac[0],first=frac[1],second=frac[2],both=frac[3])
        if kind=='null':z0=z1;rv0=rvz
        row.update(dlnz=z1-z0,drv=rvz-rv0,change=z1-z0-rvz+rv0)
        out.append(row)
        if kind=='E':
            ix=np.concatenate(keep);cat=np.vstack(table);q=X[ix]
            if os.getenv('BD_ALT_SAVE')=='1':
                # New draws are used for forecasts only, after all evidence calculations.
                loc=rng.choice(len(w),size=6144,p=w)
                writep(F/('alternative_%02d.npz'%i),meta=cat[loc],x=q[loc],g=g[ix[loc]])
            # Intrinsic velocity contrast. Instrumental trends and nightly noise excluded.
            future=motion(obs-T[0],q,g[ix],cat[:,13],cat[:,14],kind,True)
            wide,_,_=kepler(obs,cat[:,:8].copy())
            future+=wide[:,:,2]*(1.-cat[:,10,None]/(MJ*cat[:,7,None]))
            values={k:cat[:,FIELDS.index(k)] for k in ['P','K','ms','alpha','mb']}
            values.update(sini_mass=values['ms']*np.sqrt(1.-cat[:,13]**2),ecc=q[:,2],jitter=q[:,4])
            for k in [1,2,3]:values['dv_%d'%(k+1)]=future[:,k]-future[:,0]
            for key,x in values.items():
                a,b,c=ev.quant(x,w)
                stats.append(dict(i=i,series=name,control=mode,rep=rep,property=key,q16=a,q50=b,q84=c))
    if os.getenv('BD_ALT_SAVE')=='1':
        for rows,fn in [(out,'alternative'),(stats,'alt_params')]:
            for a,b in zip(rows,ev.read(fn+'_%02d'%i)):
                for k,v in a.items():
                    if isinstance(v,str):assert b[k]==v
                    else:np.testing.assert_allclose(float(b[k]),v,atol=2.e-5,rtol=.0001)
    else:
        save('alternative_%02d.csv'%i,out);save('alt_params_%02d.csv'%i,stats)
if __name__=='__main__':trial_alt(*map(int,sys.argv[1:]))

