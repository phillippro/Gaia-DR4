"""Recover relative astrometry from Gaia's samples, with no AL centroid prior.

First integrate over the unknown position of B and the flux scale on
every CCD, so that the result is sensitive to the *shape* alone. Fit
the signed relative projection blindly on the sky. Use this approximate
surface for initialization and diagnostics. A later fit retains the
absolute placement of each component on the tangent plane.
"""
from select_list import *
import numpy as np,sys,os,zlib,time
from scipy.special import logsumexp,gammaln
from scipy.optimize import minimize,differential_evolution
from scipy.interpolate import CubicSpline
from types import SimpleNamespace
WIN=P/'windows'
Y=365.25
L=1.550519768e-8
def get(key='w02'):
    d=rd(WIN/(key+'_images.csv'))
    col=lambda j:np.array([float(x[j])for x in d])
    if key.startswith('a'):
        from collections import Counter
        common=Counter(int(x['length'])for x in d).most_common(1)[0][0]
        d=[r for r in d if int(r['length'])==common]
    a=np.deg2rad(col('image_angle'))
    n=int(d[0].get('length',12))
    assert all(int(r.get('length',12))==n for r in d)
    q=SimpleNamespace(y=np.stack([col('p'+str(i))for i in range(n)],axis=1),
        width=col('width'),ref=col('offset'),theta=a,U=np.c_[np.sin(a),np.cos(a)],pf=col('pf'),cf=col('cf'),
        day=(col('time')+col('bary'))/8.64e13,sky=col('sky'),level=col('level'),flag=col('imageflag'),
        j=col('j'),fov=col('fov'),row=col('row'),ordinal=col('ordinal'),key=key)
    q.t=q.day/Y-7.5
    q.tid=np.array([int(x['tid'])for x in d],np.int64)
    if key.startswith('a'):
        q.ca=col('ca');q.nac=col('ac')
        q.al=col('al');q.peak=col('peak')
        q.origin=q.ref.copy()
        q.ref=q.ref+.5*(q.nac-1.)*q.ca
    q.ids,q.i=np.unique(q.tid,return_inverse=True)
    assert not (np.diff(q.i)<0).any()
    q.first=np.r_[0,np.flatnonzero(np.diff(q.i))+1]
    q.n=len(q.ids)
    valid=np.isfinite(q.day+q.width+q.ref+q.theta+q.pf+q.cf+q.sky+q.y.sum(1))
    assert np.all(valid|(q.flag!=0))
    if not valid.all():q=mask(q,valid)
    if key=='w02':assert q.n==44 and len(d)==350
    return q
def profile(x,w,b):
    z=1.+x*x/(2.*b*w*w)
    f=(np.exp(gammaln(b)-gammaln(b-.5))/(w*np.sqrt(2.*np.pi*b)))*z**(-b)
    return f,f*x/(w*w*z)
def variance(q,model):
    # 12 across-scan pixels per sample, and about 4.42 s per CCD.
    # Use measured background only for an initial variance scale.
    base=np.maximum(5.,53.0*q.sky)
    if 'equal'in model:return np.broadcast_to((base+175.)[:,None],q.y.shape)
    return 25.+np.maximum(base[:,None],q.y)
def design(tilt):
    if tilt:return np.stack([np.ones(12),np.arange(12)-5.5],axis=1)
    return np.ones((12,1))
def prior(model):
    if model.startswith('j2'):
        return (.82 if 'broad'in model else .77),7.4,(.34 if 'bold'in model else (.15 if 'soft'in model else .23)),1820.,460. if 'loose'not in model else 1540.
    light=.76
    if 'bright'in model:light=.90
    if 'faint'in model:light=.60
    strength=1100.;noise=260. if 'loose'not in model else 1200.
    w=.785;b=7.4
    if 'broad'in model:w=.825
    if 'sharp'in model:w=.735
    if 'moffat'in model:b=3.3;w=.71
    return w,b,light,strength,noise
def scans(q,model,high):
    w,b,light,m,s=prior(model)
    x=design('flat'not in model)
    sig=np.sqrt(variance(q,model))
    N=np.linalg.qr(x[None]/sig[:,:,None],mode='complete')[0][:,:,len(x[0]):]/sig[:,:,None]
    C=N@N.transpose(0,2,1)
    F=np.einsum('ijk,ik->ij',C,q.y)
    assert np.max(abs(C@x))<1.e-10
    d=np.linspace(-7.9,7.9,791 if high else 396)
    # Pixel location of the brighter member is marginalized over
    # 1..10. This contains all observed central peaks in these windows.
    u=np.linspace(1.,10.,451 if high else 241)
    y=np.arange(12)[None,:]-u[:,None]
    A=profile(y,w,b)[0]
    nu=np.ones(len(u));nu[[0,-1]]*=.5
    results=[];test=0.
    for start in range(0,len(d),24):
        g=d[start:start+24]
        V=A[None,:,:]+light*profile(y[None,:,:]-g[:,None,None],w,b)[0]
        T=V.reshape(-1,12)
        R=T@F.T+m/s**2
        H=(T[:,:,None]*T[:,None,:]).reshape(len(T),-1)@C.reshape(len(C),-1).T+1./s**2
        # A proper normal for total electrons from B, common to all
        # projections. Negative flux has negligible mass in baseline.
        z=.5*(R**2/H-np.log(H*s**2)-m*m/s**2)
        v=logsumexp(z.reshape(len(g),len(u),-1)+np.log(nu)[None,:,None],axis=1)-np.log(sum(nu))
        results.append(v)
        if start%72==0:
            for j in (0,42,109,len(q.y)-1):
                f=T[len(u)//2]
                a=q.y[j];c=np.diag(1./sig[j])
                Z=np.c_[x,f];A0=np.column_stack([c@Z,c@a])
                res=np.vstack([A0,np.r_[np.zeros(len(x[0])),1./s,m/s]])
                a0=np.linalg.lstsq(res[:,:-1],res[:,-1],rcond=None)[0]
                loss=np.linalg.norm(res[:,-1]-res[:,:-1]@a0)**2
                t=np.linalg.norm(N[j].T@a)**2+m*m/s**2-loss
                v0=R[len(u)//2,j]**2/H[len(u)//2,j]
                test=max(test,abs(t-v0))
    assert test<1.e-6
    return d,np.vstack(results).T,test,len(u)
def prepare(q,d,table,case):
    l=np.add.reduceat(table,q.first,axis=0)
    count=np.bincount(q.i)
    m=lambda v:np.add.reduceat(v,q.first,axis=0)/count
    pos=np.column_stack([m(z/q.width)for z in q.U.T])
    T=m(q.t)
    j=q.first
    level=q.level[j];ord0=q.ordinal[j]
    assert np.all(np.diff(T)>0.)
    good=(level>=2 if case=='agis'else level==3 if case=='clean'else level>=1)
    if case=='omit0':good&=ord0>0
    if case=='robust':
        # Prevent one high-S/N visit from setting the full scale.
        l=-np.log1p((l.max(1)[:,None]-l)/8.)*8.
    f=CubicSpline(d,l,axis=1)
    n=q.n
    p0=f.c
    def interp(x):
        # x is a matrix with rows of trials and columns of epochs.
        frac=(x-d[0])/(d[1]-d[0])
        i=np.clip(np.floor(frac).astype(int),0,len(d)-2)
        z=x-d[i]
        a=p0[:,i,np.arange(n)]
        return ((a[0]*z+a[1])*z+a[2])*z+a[3]
    z=interp(np.full((1,n),.2))[0]
    assert max(abs(z-f(.2)))<1.e-7
    Q=np.c_[pos,pos*T[:,None],.5*pos*T[:,None]**2]
    null=interp(np.zeros((1,n)))[0]
    def fn(x,k,keep=None):
        y=np.atleast_2d(x)@Q[:,:k].T
        out=interp(np.clip(y,d[0],d[-1]))-null
        if keep is None:return out
        pen=5.e3*np.maximum(abs(y)-7.65,0.)**2
        return -np.sum((out-pen)[:,keep],1)
    return fn,good,Q,f,l,T,level
def fit(q,d,tab,case,model,top):
    f,ok,X,S,lv,t,level=prepare(q,d,tab,case)
    seed=zlib.crc32(f'pair_blind_{q.key}_{model}_{case}'.encode())
    base=dict(model=model,sample=case,seed=seed,n=sum(ok),nccd=sum(ok[q.i]),**top)
    bounds=[(-420.,420.)]*2+[(-65.,65.)]*2+[(-8.,8.)]*2
    def solve(k,active,starts,blind=True):
        ff=lambda x:f(x,k,active)[0]
        cand=[]
        if blind:
            g=differential_evolution(lambda x:f(x.T,k,active),bounds[:k],vectorized=True,updating='deferred',
                      seed=seed+k,popsize=20,maxiter=150,tol=1.e-9,polish=False)
            starts=starts+[g.x,-g.x]
        for x in starts:
            u=minimize(ff,x,method='L-BFGS-B',bounds=bounds[:k],options=dict(ftol=1.e-13,gtol=1.e-7))
            cand.append(u)
        return min(cand,key=lambda y:y.fun).x
    answer=[];events=[]
    prev=[]
    s=np.linalg.norm(X[:,:2],axis=1)
    for k in [2,4,6]:
        x=solve(k,ok,prev,blind=k<6)
        direct=f(x,k)[0]
        g=X[:,:k]@x
        pred=np.zeros(q.n)
        for block in range(4):
            omit=np.arange(q.n)*4//q.n==block
            mask=ok&~omit
            y=solve(k,mask,[x,-x],False)
            pred[omit]=f(y,k)[0,omit]
        r=dict(**base,dim=k,E=x[0],N=x[1],sep=np.hypot(*x[:2]),pa=np.degrees(np.arctan2(*x[:2]))%360.,
            gain=sum(direct[ok]),mirror=sum(f(-x,k)[0,ok]),cv=sum(pred[ok]),held=sum(pred[~ok]),positive=sum(pred[ok]>0.))
        if k>2:r.update(pmE=x[2],pmN=x[3])
        if k>4:r.update(accE=x[4],accN=x[5])
        answer.append(r)
        if k==4:
            pref=lv.max(1)
            for j in range(q.n):
                dmax=d[lv[j].argmax()]
                row=dict(model=model,sample=case,tid=q.ids[j],ordinal=int(q.ordinal[q.first[j]]),t=t[j],tier=int(level[j]),
                   use=int(ok[j]),dmax=dmax/s[j],fit=g[j]/s[j],res=(dmax-g[j])/s[j],gain=direct[j],cv=pred[j],
                   loss=pref[j]-S(g[j])[j])
                events.append(row)
        prev=[np.r_[x,0.,0.]]
    return answer,events
def mask(q,keep):
    n=len(q.i)
    for name in list(vars(q)):
        a=getattr(q,name)
        if isinstance(a,np.ndarray) and len(a)==n:setattr(q,name,a[keep])
    q.ids,q.i=np.unique(q.tid,return_inverse=True)
    q.first=np.r_[0,np.flatnonzero(np.diff(q.i))+1]
    q.n=len(q.ids)
    return q
def run(tag,k,m,high,src=None):
    q=get(k)
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    t=time.time()
    if k=='w22':
        q=mask(q,q.flag==0)
        assert len(q.i)==612 and q.n==81 and max(q.y.ravel())<5000.
    if src is None:d,v,e,points=scans(q,m,high)
    else:
        with np.load(WIN/src/f'profile_{k}_{m}.npz')as f:
            d,v=f['d'],f['v']
        base=rd(WIN/src/f'blind_{k}_{m}.csv')[0]
        e,points=float(base['profile_check']),int(base['centres'])
        use=(q.flag==0)
        assert np.max(q.y[use])<5000.
        v=v[use]
        q=mask(q,use)
        assert q.n==44 and len(q.i)==341
    summary=[];events=[]
    for case in ['all','agis','clean','omit0','robust']:
        h,a=fit(q,d,v,case,m,dict(profile_check=e,dpoints=len(d),centres=points))
        summary+=h;events+=a
        print(m,case,np.round([h[1][u]for u in ['E','N','pmE','pmN','gain','mirror']],3),time.time()-t,flush=True)
    np.savez_compressed(dest/f'profile_{k}_{m}.npz',d=d,v=v)
    save(dest/f'blind_{k}_{m}.csv',summary,list(dict.fromkeys(k for t in summary for k in t)))
    save(dest/f'visits_{k}_{m}.csv',events)
if __name__=='__main__':
    tag,key,models,level=sys.argv[1:5]
    run(tag,key,models.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(level),*sys.argv[5:])
