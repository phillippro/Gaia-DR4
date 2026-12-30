"""Photometric diagnostics and detrending for the wide-pair TESS fields."""
from select_list import *
import numpy as np,os,sys,zlib,time
from scipy.linalg import qr
from scipy.sparse import csr_matrix
from types import SimpleNamespace
U=P/'ffi';B=U/'pack';TWO=2.*np.pi
def seed(text):return zlib.crc32(('TESS_W1_'+text).encode())
def mad(x):
    return 1.4826*np.median(np.abs(x-np.median(x,axis=0)),axis=0)
def reader(key,case='full',site='B'):
    out=[]
    mix=np.array([float(k in {'H':'AC','M':'AB','T':'ABC'}.get(site,site))for k in 'ABC'])
    assert mix.sum()>0
    with np.load(B/f'{key}_{case}.npz')as f:
        for s in sorted({int(k.split('_')[0])for k in f.files}):
            def col(k):return f[f'{s}_{case}_'+k].astype(float)
            t=col('t')
            if site=='B':t+=col('diff')/86400.
            n=col('nn');dt=col('dt')*n
            a=col('a');err=col('err');p=col('p')
            assert np.min(np.diff(t))>.002 and min(n)>0
            # Additional unresolved checks. H = A+C, M = A+B, T = all.
            cov=col('cov');v=np.sqrt(np.diag(cov));rho=cov/np.outer(v,v)
            y=a@mix
            sig=np.sqrt(((err*mix@rho)*(err*mix)).sum(1))
            out.append(SimpleNamespace(key=key,case=case,site=site,s=s,t=t,a=a,err=err,p=p,n=n,dt=dt,y=y,
                sig=sig,ref=col('flux')@mix,offset=col('offset').astype(int),cov=col('cov')))
    return out
def design(d,method,ok):
    t=d.t[ok];p=d.p[ok]
    x=(t-t.mean())/np.ptp(t)*2.
    F=[np.ones(len(t)),x,x*x,x**3]
    # Substantial downlink gaps can have different zero points.
    for q in np.flatnonzero(np.diff(t)>.42):
        if min(q+1,len(t)-1-q)<45:continue
        F.append((t>t[q]).astype(float))
    z=(p-np.median(p,axis=0))/np.maximum(1.e-8,mad(p))
    if method!='time':
        F.extend(z[:,:5].T)
        if method not in ('linear','sky'):
            a,b,c=z[:,:3].T
            F.extend([a*a,a*b,b*b,c*c,a*c,b*c])
            if method!='motion':F.extend(z[:,5:].T)
    A=np.column_stack(F)
    s=np.linalg.norm(A,axis=0)
    Q,R,O=qr(A/np.maximum(s,1.e-6),mode='economic',pivoting=True)
    return Q[:,abs(R.diagonal())>1.e-6]
def robust(A,y,e):
    # Huber fit to estimate the nuisance coefficients. The weights for
    # the scientific score below do not depend on a candidate period.
    w=1./np.clip(e/np.median(e),.5,2.5)**2
    r=w.copy()
    for _ in range(6):
        G=A.T*r
        M=np.linalg.solve(G@A,G)
        fit=M@y
        res=y-A@fit
        s=mad(res)
        r=w*np.minimum(1.,3.5*s/np.maximum(1.e-12,abs(res)))
    return M,res,s
def smooth(t,wid):
    # Gap at the centre to avoid removing a short box at its midpoint.
    # Ignore isolated samples using a common minimum support threshold.
    lo=.10
    a=np.searchsorted(t,t-wid*2.8)
    b=np.searchsorted(t,t-lo)
    c=np.searchsorted(t,t+lo)
    d=np.searchsorted(t,t+wid*2.8)
    n=b-a+d-c
    j=np.repeat(np.arange(len(t)),n)
    k=np.arange(len(j))-np.repeat(np.cumsum(n)-n,n)
    k=np.where(k<b[j]-a[j],a[j]+k,c[j]+k-b[j]+a[j])
    w=np.exp(-.5*((t[j]-t[k])/wid)**2)
    w/=np.bincount(j,w,minlength=len(t))[j]
    return csr_matrix((w,k,np.r_[0,np.cumsum(n)]),shape=(len(t),len(t))),n
def process(d,method='main',fast=True):
    t=d.t
    ok=np.ones(len(t),bool)
    if fast:
        width=.64 if method=='long'else .31
        # A repeated removal makes the test independent of the order
        # in which small islands were found.
        while True:
            tt=t[ok];l=lambda h:np.searchsorted(tt,tt+h)
            n=l(2.8*width)-l(.10)+l(-.10)-l(-2.8*width)
            if min(n)>=7:break
            ok[np.flatnonzero(ok)[n<7]]=False
    X=design(d,method,ok)
    y=d.y[ok].copy();e=d.sig[ok];t=t[ok]
    M,r,s=robust(X,y,e)
    u=r.copy();S=None
    if fast:
        S,n=smooth(t,width)
        assert n.min()>=7
        u-=S@np.clip(r,-4.*s,4.*s)
    z=mad(u)
    noise=mad(np.diff(u))/np.sqrt(2.)
    slot=np.floor((t-t[0])/1.4).astype(int)
    lens=np.bincount(slot)
    scale=np.array([mad(u[abs(slot-k)<=1]) if lens[k] else 0. for k in range(len(lens))])[slot]
    zt=np.sqrt(.50*z*z+.50*scale*scale)
    sd=np.clip(zt,.67*z,2.25*z)*np.sqrt(np.clip(e/np.median(e),.65,2.5))
    w=1./sd**2
    if method=='flat':w[:]=1./z**2
    clip=7.5 if method!='open'else 17.
    val=np.clip(u,-clip*z,clip*z)
    val-=np.average(val,weights=w)
    h=SimpleNamespace(s=d.s,d=d,ok=ok,t=t,w=w,y=val,dt=d.dt[ok],sig=e,r=r,z=z,M=M,X=X,S=S,clip=clip,raw=y,u=u)
    h.info=dict(key=d.key,case=d.case,site=d.site,method=method,sector=d.s,fast=int(fast),n=len(t),epochs=sum(d.n[ok]),
                columns=X.shape[1],raw=mad(y),res=s,core=z,diff=noise,nclip=sum(abs(u)>clip*z),flux=d.ref,
                formal=np.median(e),relative=z/d.ref,start=t[0],end=t[-1],
                gain=np.sqrt(np.average(val*val,weights=w))/z)
    return h
def series(key,case='full',site='B',method='main',fast=True,select='all'):
    raw=reader(key,case,site)
    if select!='all':
        if select in ('early','mid','late'):
            raw=[d for d in raw if ['early','mid','late'][int(d.s>=40)+int(d.s>=70)]==select]
        elif select=='first':raw=[d for d in raw if d.s<70]
        elif select.startswith('no'):raw=[d for d in raw if d.s!=int(select[2:])]
        else:raw=[d for d in raw if d.s in map(int,select.split('+'))]
    g=[process(d,method,fast)for d in raw]
    k=np.repeat(np.arange(len(g)),[len(v.t)for v in g])
    def cat(c):return np.concatenate([getattr(a,c)for a in g])
    w=cat('w');base=w.mean();t=cat('t');z=cat('y')
    assert np.min(np.diff(t))>0. and np.isfinite(z).all()and np.min(w)>0.
    lab=dict(key=key,case=case,site=site,method=method,selection=select,fast=int(fast))
    return SimpleNamespace(lab=lab,blocks=g,gid=k,t=t,dt=cat('dt'),y=z,w=w/base,sd=base**(-.5),freq=1./np.ptp(t))
def block_sign(t,num,rng,width):
    if width=='sector':
        group=(np.diff(t,prepend=t[0])>4.).cumsum()
        return rng.choice([-1.,1.],(int(group.max()+1),num))[group]
    v=float(width)
    if v<.003:return rng.choice([-1.,1.],(len(t),num))
    a=np.floor((t-t[0])[:,None]/v+rng.random(num)).astype(int)
    # One sign per populated block per column.
    g=np.r_[np.zeros((1,num),int),(np.diff(a,axis=0)!=0).cumsum(axis=0)]
    return rng.choice([-1.,1.],(int(g.max()+1),num))[g,np.arange(num)]
if __name__=='__main__':
    for key in ('w23','w30','w33'):
        for site in 'ABC':
            a=series(key,site=site)
            print(key,site,len(a.t),round(a.sd,3),[round(v.info['relative'],3)for v in a.blocks])
