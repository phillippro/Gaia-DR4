"""Local floating ephemeris stress test at the influential systems. Not an orbit catalogue."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import model as md, numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.linalg import block_diag
from multiprocessing import get_context
import ctypes,sys
from numpy import pi
lib=ctypes.CDLL('./kepler.so')
fn=lib.eval
fn.argtypes=[ctypes.c_int]*5+[np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')]*5
fn.restype=None
def target(x):
    na=len(x.t);n=na+len(x.tr);d=len(x.planets)
    H=np.ascontiguousarray(block_diag(x.qa,x.qr).T)
    ar=np.zeros((n,4)); ar[:,0]=np.r_[x.t,x.tr]+7
    ar[:na,1]=x.S*x.pl/x.err; ar[:na,2]=x.C*x.pl/x.err;ar[na:,3]=1/x.er
    o=np.r_[x.ya,x.yrv]
    def resid(y):
        y=np.ascontiguousarray(y.reshape(-1,7*d))
        out=np.empty((len(y),n))
        fn(n,na,len(H),len(y),d,ar,H,o,y,out)
        return out
    return resid
def work(name):
    x=md.observations(name);n=len(x.planets)
    rng=np.random.default_rng(982+int(x.h.hip))
    err=target(x)
    base=[];lo=[];hi=[]
    for q in x.planets:
        p,e,w,tp=q.orb
        base.extend([np.log(p),np.sqrt(e)*np.cos(w),np.sqrt(e)*np.sin(w),w+2*pi*((-7-tp)/p%1),np.log(q.k),0.,0.])
        # Restrict each companion to the local RV mode, retaining edge spill.
        fac=2.5 if name=='4203' and q.a>4 else 1.25
        lo.extend([np.log(p/fac),-.94,-.94,base[-4]-pi,np.log(.2*q.k),-.99997,-60])
        hi.extend([np.log(p*fac),.94,.94,base[-4]+pi,np.log(4*q.k),.99997,60])
    base=np.asarray(base);lo=np.asarray(lo);hi=np.asarray(hi)
    def prob(Y):
        ok=np.all((Y>lo)&(Y<hi),axis=1)&np.all(Y[:,1::7]**2+Y[:,2::7]**2<.89,axis=1)
        lp=np.full(len(Y),-np.inf)
        lp[ok]=-.5*np.sum(err(Y[ok])**2,axis=1)
        return lp
    def obj(Y):
        # Smoothly keep the optimizer within e<1.
        z=Y.copy()
        e=z[1::7]**2+z[2::7]**2
        z[1::7]/=np.sqrt(np.maximum(1,e/.89));z[2::7]/=np.sqrt(np.maximum(1,e/.89))
        return np.r_[err(z)[0],1e4*np.maximum(0,e-.89)]
    fits=[]
    for ii in range(9):
        y=base.copy()
        y[5::7]=rng.uniform(-.9,.9,n);y[6::7]=rng.uniform(-pi,pi,n)
        fit=least_squares(obj,y,bounds=(lo,hi),max_nfev=220,ftol=1e-8)
        fits.append(fit)
    best=min(fits,key=lambda z:z.cost)
    sig=np.linalg.pinv(best.jac.T@best.jac,rcond=1e-12)
    eig,W=np.linalg.eigh(sig)
    s=W*np.sqrt(np.clip(eig,1.e-11,1.))
    def chain():
        # Differential evolution with alternating ensembles. Coordinates are
        # log P, sqrt(e) cos w, sqrt(e) sin w, mean longitude, log K, cos i and node.
        N=32
        Y=best.x+rng.normal(size=(N,n*7))@s.T*.22
        Y[:,5::7]=np.clip(Y[:,5::7],-.99996,.99996)
        ll=prob(Y);Y[~np.isfinite(ll)]=best.x;ll=prob(Y)
        samples=[];accept=0
        for ii in range(1750):
            for j in (0,1):
                ids=np.arange(j,N,2); donor=Y[1-j::2];a=rng.integers(0,len(donor),len(ids));b=(a+rng.integers(1,len(donor),len(ids)))%len(donor)
                scale=.95 if ii%9==0 else 2.38/np.sqrt(n*14)
                T=Y[ids]+scale*(donor[a]-donor[b])+rng.normal(size=(len(ids),n*7))@s.T*.04
                T[:,6::7]=best.x[6::7]+(T[:,6::7]-best.x[6::7]+pi)%(2*pi)-pi
                lt=prob(T)
                ok=(lt-ll[ids])>np.log(rng.random(len(ids)))
                Y[ids[ok]]=T[ok];ll[ids[ok]]=lt[ok];accept+=ok.sum()
            if ii>=750 and ii%5==0:samples.append(Y.copy())
        return np.vstack(samples),accept/(1750*N)
    a,ar=chain();b,br=chain()
    draws=np.vstack([a,b])
    # Include CLS host mass uncertainty as a common post-fit perturbation.
    M=rng.normal(x.M,ms.loc[name,'mass_err_c'],len(draws))
    results=[];state=np.zeros(len(draws),int)
    for j,q in enumerate(x.planets):
        lp,h,k,phase,lk,c,o=draws[:,j*7:j*7+7].T
        p=np.exp(lp);ecc=h*h+k*k
        ax=np.exp(lk)*p*np.sqrt((1-ecc**2)/(1-c*c))/(2*pi*md.AU)
        m=0
        for _ in range(12):m=ax*((M+m)/p)**(2/3)
        r=((M+m)*p*p)**(1/3);m*=md.mj
        ok=win.loc[name,'det'+q.j]
        k1=(r>=1)&(r<4)&(m>=.1)&(m<13)
        k2=(r>=4)&(r<8)&(m>=.3)&(m<3)
        state|=int(ok)*(k1.astype(int)+2*k2.astype(int))
        data=dict(name=name,j=q.j,hit=ok,accept=(ar+br)/2,best_chi2=best.cost*2,npar=n*7,pA=k1.mean(),pB=k2.mean(),pB_run1=k2[:len(a)].mean(),pB_run2=k2[len(a):].mean())
        for par,z in [('P',p),('e',ecc),('a',r),('m',m),('K',np.exp(lk))]:
            for suff,val in zip(('16','50','84'),np.quantile(z,[.16,.5,.84])):data[par+suff]=val
        results.append(data)
    return results,[name,*(np.bincount(state,minlength=4)/len(state))]
if __name__=='__main__':
    md.load()
    win=pd.read_csv('results/windows.csv',dtype={'name':str}).set_index('name')
    ms=pd.read_table(md.base/'inputs/stars.tsv',dtype={'name':str}).set_index('name')
    keys='114783 141399 4203 13931 134987 154345 136925 187123 190360 75732 72659 87883'.split()
    out=[];ps=[]
    with get_context('fork').Pool(6) as pool:
        for d,p in pool.imap_unordered(work,keys):
            print(d,flush=True);out+=d;ps.append(p)
    pd.DataFrame(out).sort_values(['name','j']).to_csv('results/flexible_orbits.csv',index=False)
    pd.DataFrame(ps,columns='name p0 pA pB pAB'.split()).sort_values('name').to_csv('results/flex.csv',index=False)
