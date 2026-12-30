"""Reconstruct archived CRIRES+ models and estimate their amplitudes
at fixed orbital shapes in the other reductions. A conditional spectral
diagnostic. Periods and phases were chosen using these observations.
No alternative reductions are combined as independent observations.
"""
from pathlib import Path
import csv,os,sys,time
from functools import lru_cache
import numpy as np
from scipy.special import logsumexp,ndtr
from scipy.linalg import helmert
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent
H=D/'profiles'
S=H/'clock'
T=2.*np.pi
Y=np.loadtxt(D/'published.dat')
T0=Y[0,0]
def load(path):return list(csv.DictReader(open(path)))
def put(path,rows):
    with open(path,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def arch(id):
    a='updated'+str(id)
    z=load(H/(a+'.csv'))
    data=np.array([[float(r[k]) for k in ('time','velocity','sd','residual')]for r in z])
    p={r['parameter']:float(r['value'])for r in load(H/(a+'_params.csv'))}
    v=[]
    for j in range(1,2 if id==1 else 3):
        per,K,M,h,q=[p[k+' '+str(j)] for k in ['Period','Amplitude','Phase','Ecc_sin','Ecc_cos']]
        v.append([per,K,M,h*h+q*q,np.arctan2(h,q)])
    return data,p,np.array(v)
def orb(t,X):
    P,K,M0,e,w=X.T
    M=(t[:,None]*T/P+M0+np.pi)%T-np.pi;E=M.copy()
    for i in range(16):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    assert abs(E-e*np.sin(E)-M).max()<1.e-10
    f=2.*np.arctan2(np.sqrt(1.+e)*np.sin(.5*E),np.sqrt(1.-e)*np.cos(.5*E))
    return np.cos(f+w)+e*np.cos(w)
ref1=arch(1);ref2=arch(88)
amps=np.r_[ref1[2][:,1],ref2[2][:,1]]
def template(t):return np.c_[orb(t-T0,ref1[2]),orb(t-T0,ref2[2])]
def check():
    S.mkdir(exist_ok=True)
    rows=[];ref=[]
    for j,(v,p,A)in enumerate([ref1,ref2],1):
        t,y,e,r=v.T
        w=orb(t,A)@A[:,1];c=p['Offset 1']
        np.testing.assert_allclose(Y[:,0]-T0,t,rtol=0.,atol=1.e-8)
        np.testing.assert_allclose(Y[:,2],e,rtol=0.,atol=1.e-8)
        np.testing.assert_allclose(Y[:,1]-Y[0,1],y-y[0],rtol=0.,atol=1.e-7)
        err=max(abs(r-(y-c-w)))
        assert err<1.e-7
        for k,x in enumerate(A,1):
            rows.append(dict(n=j,component=k,P=x[0],K=x[1],M0=x[2],e=x[3],w=x[4],
                 start=T0,intercept=c,jitter=p['Jitter 1'],residual_error=err,
                 chi=np.sum(r*r/(e*e+p['Jitter 1']**2)),nights=len(y)))
        for i in range(len(t)):
            ref.append(dict(n=j,bjd=Y[i,0],vel=y[i],sd=e[i],forecast=w[i]+c,residual=r[i],difference=y[i]-w[i]-r[i]-c))
    put(S/'archive.csv',rows);put(S/'epochs.csv',ref)
    print(rows,flush=True)
def spec(k,keep='all'):
    if k=='published':
        t=Y[:,0].copy();Q=helmert(len(t))
        b=Y[:,1][None,:];A=np.diag(Y[:,2]**2)
    else:
        x=np.load(H/('fit_'+k+'.npz'));t=x['time']
        Q=x['Q']
        b=x['v'].reshape(-1,len(Q))@Q*1.e3
        V=np.kron(np.eye(len(b)),Q)
        A=V.T@x['C']@V*1.e6
        np.testing.assert_allclose(b[0],x['vel'],atol=1.e-5)
    s=1+(t>2460500.).astype(int)+(t>2460900.).astype(int)
    near=abs(t[:,None]-Y[:,0]);comm=near.min(1)<.1
    low=np.min(abs(t[:,None]-Y[np.array([1,2,11,12]),0]),axis=1)<.1
    if k!='published':assert comm.sum()==21 and low.sum()==4
    valid={'all':np.ones(len(t),bool),'same':comm if k!='published' else
       np.isin(np.arange(23),np.arange(21)),'no_low':~low,
       'no1':s!=1,'no2':s!=2,'no3':s!=3}[keep]
    # For a velocity omission project out all unobserved dates after
    # fitting the original common template. Profile data still come from
    # that template. This is not a retraining experiment.
    Q=helmert(valid.sum())@np.eye(len(t))[valid]
    H0=np.kron(np.eye(len(b)),Q)
    B=b@Q.T
    M=H0@A@H0.T
    G=Q@template(t)
    np.testing.assert_allclose(Q@Q.T,np.eye(len(Q)),atol=1.e-9)
    assert np.linalg.eigvalsh(M).min()>0.
    return B,M,G
def gl(l,h,n):
    x,w=leggauss(n);return l+(h-l)*(.5+.5*x),.5*w*(h-l)
def normalgrid(n,s=.70):
    # Normalized Gaussian-weighted tensor product using separate
    # panels for the two slopes near all posterior peaks.
    if n==0:return np.zeros((1,2)),np.ones(1)
    def axes(edges):
        x,w=np.concatenate([gl(a,b,n)for a,b in zip(edges,edges[1:])],axis=1)
        v=w*np.exp(-.5*(x/s)**2)/(s*np.sqrt(T))
        assert abs(v.sum()-1.)<.00001
        return x,v
    a,x=axes([-6.,-1.75,-.8,-.35,-.13,.075,.32,.78,1.75,6.])
    b,y=axes([-6.,-1.75,-.86,-.65,-.435,-.25,-.045,.21,.55,1.,1.75,6.])
    return np.stack(np.meshgrid(a,b,indexing='ij'),axis=-1).reshape(-1,2),np.outer(x,y).ravel()
def project(B,M,xy):
    n=B.shape[1];v=np.c_[np.ones(len(xy)),-xy][:,:len(B)]
    b=v@B
    C=np.einsum('ia,ib,akbl->ikl',v,v,M.reshape(len(B),n,len(B),n),optimize=True)
    return b,.5*(C+C.transpose(0,2,1))
def batch(B,M,G,z,w,m,unit,check):
    n=G.shape[0];size=len(z)
    b,C=project(B,M,z)
    d,Q=np.linalg.eigh(C)
    assert d.min()>0.
    jit,h=gl(0.,200.,m)
    s=d[:,None,:]+jit[None,:,None]**2
    total=np.concatenate([b[:,:,None],np.broadcast_to(G,(size,n,3))],-1)
    W=np.einsum('nij,nik->njk',Q,total)
    R=np.einsum('nij,nik->nijk',W,W)
    q=(1./s)@R.reshape(size,n,16);q=q.reshape(-1,4,4)
    ld=np.log(s).sum(2).ravel()
    base=-.5*(ld+q[:,0,0]+n*np.log(T))
    lm=(np.log(w)[:,None]+np.log(h/200.)).ravel()
    out={'ctrl':[base+lm]}
    scale=unit**-2
    for a,ii in [('one',[1]),('two',[2,3]),('outer',[2])]:
        k=len(ii);K=amps[np.array(ii)-1]
        t=q[:,ii,0];F=q[:,ii][:,:,ii]
        H0=F+np.eye(k)*scale
        z0=H0[:,0,0]
        if k==1:
            cov=1./H0;logdet=np.log(z0)
        else:
            r=H0[:,0,1];u=H0[:,1,1];det=z0*u-r*r
            cov=np.array([[u,-r],[-r,z0]]).transpose(2,0,1)/det[:,None,None]
            logdet=np.log(det)
        est=(cov@t[:,:,None])[:,:,0]
        V=(est*t).sum(1)
        diag=np.diagonal(cov,axis1=1,axis2=2)
        fixed=base+t@K-.5*(F@K*K).sum(1)
        free=base+.5*V-.5*logdet-k*np.log(unit)
        out[a]=[free+lm,est,diag];out[a+'F']=[fixed+lm]
        if check:
            # Integrate the conditional amplitudes again as a dense
            # covariance and the fixed ephemeris as a displacement.
            for i,j in [(0,0),(size//2,m//2),(size-1,m-1)]:
                v=b[i];A=C[i]+np.eye(n)*jit[j]**2
                W=G[:,np.array(ii)-1]
                def calc(r,M):return -.5*(r@np.linalg.solve(M,r)+np.linalg.slogdet(M)[1]+n*np.log(T))
                for x,y in [(base,calc(v,A)),(fixed,calc(v-W@K,A)),(free,calc(v,A+unit**2*W@W.T))]:
                    assert abs(x[i*m+j]-y)<1.e-7,(a,x[i*m+j],y)
    ans={}
    slopes=np.repeat(z,m,axis=0)
    data=np.c_[slopes,np.tile(jit,size)]
    for a,v in out.items():
        ell=logsumexp(v[0]);weight=np.exp(v[0]-ell)
        moment=[ell,*list(weight@data)]
        if len(v)>1:
            _,u,d=v
            p=ndtr(-u/np.sqrt(d))
            moment.extend([*list(weight@u),*list(weight@(u*u+d)),*list(weight@p)])
        ans[a]=moment
    return ans
def one(k,keep,n,m,unit=250.):
    B,M,G=spec(k,keep)
    z,w=normalgrid(n)
    assert n==0 or len(B)>1
    pieces=[batch(B,M,G,z[i:i+256],w[i:i+256],m,unit,i==0)for i in range(0,len(z),256)]
    out={}
    for a in pieces[0]:
        u=np.array([x[a]for x in pieces])
        ell=logsumexp(u[:,0]);v=np.exp(u[:,0]-ell)@u[:,1:]
        x=dict(extraction=k,held=keep,slopes=int(n>0),order=n,jitter_order=m,scale=unit,n=len(G)+1,
              label=a,ln=ell,even=v[0],odd=v[1],J=v[2])
        if len(v)>3:
            q=(len(v)-3)//3
            est,y,p=v[3:].reshape(3,-1);sd=np.sqrt(y-est**2)
            for j in range(q):x.update({'K'+str(j+1):est[j],'sd'+str(j+1):sd[j],'neg'+str(j+1):p[j]})
        out[a]=x
    for a,v in out.items():v.update(delta=v['ln']-out['ctrl']['ln'])
    return list(out.values())
sets=['published','standard','d50_s075','nl0','nl5','ext_wide','ext_flat','ext17_wide','ext19_wide',
      'obsFull','short','long','optA_wide','optB_wide','dryA_wide','dryB_wide','d35_s075','d20_s075','d50_s025']
core=['published','standard','d50_s075','nl5','ext_wide','obsFull']
design=[(k,x)for k in sets for x in (['all','same','no_low','no1','no2','no3']if k in core else ['all'])]
def run(i,trial=False):
    S.mkdir(exist_ok=True)
    k,x=design[i]
    start=time.time()
    rows=[]
    for high in (0,1):
        m=[36,60][high]
        rows.extend(one(k,x,0,m))
        if len(spec(k,x)[0])>1:rows.extend(one(k,x,[12,20][high],m))
        print(k,x,high,rows[-1]['ln'],time.time()-start,flush=True)
    put(S/(('test'if trial else 'compare')+f'_{i:02d}.csv'),rows)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    elif sys.argv[1]=='mini':
        for k in sets:print(k,spec(k)[0].shape)
        for k in core:print(k,one(k,'all',0,36)[1])
    else:run(int(os.environ.get('SLURM_ARRAY_TASK_ID',0)),sys.argv[1]=='test')

