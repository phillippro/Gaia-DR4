"""Separate checks on Gaia photometry with visit-block randomizations.

Blind peaks are selected elsewhere. Gaia periods in the trial list are
cross-checks on the same data, not independent detections. Bound the
number of additional local frequency trials and retain their maximum.
"""
from select_list import *
import os,sys,zlib
import numpy as np
from scipy.linalg import qr
U=P/'ffi'
def mad(y):return 1.4826*np.median(abs(y-np.median(y)))
def trigs(t,f):
    s=2.*np.pi*(t-2500.)*f
    return np.column_stack([np.cos(s),np.sin(s)])
def basis(t,angle,mode,key):
    u=(t-np.mean(t))/np.ptp(t)
    X=[np.ones(len(t)),u]
    if mode!='all':
        X.extend([fn(k*angle)for k in [2,4,6]for fn in (np.cos,np.sin)])
    if mode=='season':
        X.extend([u*u,np.cos(2.*np.pi*u*np.ptp(t)/365.25),np.sin(2.*np.pi*u*np.ptp(t)/365.25)])
        X.extend([fn(k*angle)for k in [1,3]for fn in (np.cos,np.sin)])
    if mode=='rotate':
        assert key=='w33'
        for k in [1,2,3,4]:
            X.extend(trigs(t,k/(1.03011357534044*(1.-1.550519768e-8))).T)
    return np.column_stack(X)
def clean(t,y,e,X):
    scale=max(mad(y),np.median(e))
    y=y.copy()
    r=y.copy()
    for _ in range(6):
        z=np.hypot(e,np.sqrt(max(scale**2-np.median(e)**2,.01*scale**2)))
        z=np.clip(z,.5*scale,4.*scale)
        w=np.minimum(1.,3.5*z/np.maximum(abs(r),1.e-10))**.5/z
        beta=np.linalg.lstsq(X*w[:,None],y*w,rcond=1.e-8)[0]
        r=y-X@beta
        scale=max(mad(r),.25*np.median(e))
    z0=np.clip(r,-5.*scale,5.*scale)
    u=z0*w
    Q,R,_=qr(X*w[:,None],mode='economic',pivoting=True)
    Q=Q[:,abs(R.diagonal())>1.e-7*np.max(abs(R.diagonal()))]
    u-=Q@(Q.T@u)
    return u,w,Q,scale,sum(abs(r)>5.*scale)
def model(t,w,Q,f):
    X=trigs(t,f)*w[:,None]
    X-=Q@(Q.T@X)
    G=X.T@X
    L=np.linalg.cholesky(G)
    M=np.linalg.solve(L,X.T)
    assert np.max(abs(M@M.T-np.eye(2)))<1.e-6
    return M,np.linalg.inv(G)@X.T
def signs(t,d,n,sd):
    block=np.floor((t+73.185)/d)
    ix,idx=np.unique(block,return_inverse=True)
    x=np.random.default_rng(sd).integers(0,2,(len(ix),n),dtype=np.int8)*2-1
    return x[idx],len(ix)
def run(tag,key,site,band,n):
    with np.load(U/'pack/gaia.npz')as z:k=z[key+site+'_'+band]
    periods={a['name']:float(a['period'])for a in rd(U/'clock_periods.csv')if a['key']==key}
    out=U/tag;out.mkdir(exist_ok=True)
    result=[]
    for mode in ['all','angle','season']+(['rotate']if key=='w33'else []):
        ok=np.isfinite(k[:,:3]).all(1)
        if mode!='all':ok&=np.isfinite(k[:,3])
        t,y,e,h=k[ok].T
        if len(t)<32:continue
        base=np.median(y);y=y/base-1.;e=e/base
        X=basis(t,h,mode,key)
        r,w,Q,scatter,clipped=clean(t,y,e,X)
        lev=np.sum(Q*Q,1)
        n0=len(t)-Q.shape[1]
        trials=[];columns=[]
        for name,p in periods.items():
            if mode=='rotate'and name not in ('short33','ztf33B','b33','c33','box33'):continue
            df=1./np.ptp(t)
            freq=1./p+df*np.linspace(-1.5,1.5,37)
            pair=[model(t,w,Q,f)for f in freq]
            columns.append(np.vstack([u[0]for u in pair]))
            trials.append((name,p,freq,pair[18][1]))
        A=np.vstack(columns)
        obs=np.sum((A@r).reshape(-1,37,2)**2,2);steady=obs[:,18]
        assert np.isfinite(A).all()
        for d in [1.,7.]:
            sd=zlib.crc32(str(['fluxmonitor',key,site,band,mode,d]).encode())
            m,groups=signs(t,d,n,sd)
            z=r[:,None]*m/np.sqrt(np.maximum(1.-lev,.20))[:,None]
            # Refit the same baseline on all null draws. Each trial is
            # already residualized, checked against the explicit projection.
            v=A@z
            check=np.max(abs(v[:,:10]-A@(z[:,:10]-Q@(Q.T@z[:,:10]))))
            assert check<1.e-6
            scores=(v.reshape(-1,37,2,n)**2).sum(2)
            fixed=scores[:,18,:];mx=scores.max(1)
            for j,(name,p,f,op)in enumerate(trials):
                B=op@r;err=op@z
                assert abs((np.linalg.lstsq(np.c_[X,trigs(t,1./p)]*w[:,None],r,rcond=1.e-8)[0][-2:]-B)).max()<1.e-5
                amp=np.linalg.norm(B)
                offset=np.arctan2(B[1],B[0])/(2.*np.pi)
                cov=err@err.T/n
                q=np.argmax(obs[j]);local=obs[j,q]
                pval=lambda a,b:(1.+sum(a>=b))/(n+1.)
                lab=dict(key=key,site=site,band=band,mode=mode,days=d,name=name,period=p,visits=len(t),groups=groups,
                         n=n,seed=sd,base=base,rank=len(t)-n0,clipped=clipped,scatter=scatter,check=check,leverage=max(lev))
                result.append(dict(**lab,power=steady[j],p=pval(fixed[j],steady[j]),family=pval(fixed.max(0),steady[j]),
                    local=local,at=1./f[q],window=pval(mx[j],local),any_window=pval(mx.max(0),local),
                    trials=len(trials),frequencies=37,amplitude=amp,cos=B[0],sin=B[1],
                    cos_err=np.sqrt(cov[0,0]),sin_err=np.sqrt(cov[1,1]),cov=cov[0,1],phase=offset,
                    noise95=np.quantile(np.linalg.norm(err,axis=0),.95),first=t.min(),last=t.max()))
    save(out/f'signal_{key}{site}_{band}.csv',result)
    print(key,site,band,len(result))
if __name__=='__main__':
    from itertools import product
    key,site,band=list(product(['w23','w30','w33'],'AB',['g','rp','bp']))[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    run(sys.argv[1],key,site,band,int(sys.argv[2]))

