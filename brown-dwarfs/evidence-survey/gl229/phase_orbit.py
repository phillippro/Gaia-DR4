"""GL 229 Ba–Bb binary inference using public closure phases and two RVs per epoch.

For a fully measured spectral channel remove the one redundant triangle
direction. With exactly three, use the corresponding full-rank submatrix.
Covariance includes ±1/3 for triangles with a common baseline, an additive
night-specific phase jitter, and an exchangeable common component across
wavelengths within the exposure. Correlations act in whitened kernel space.
The likelihood contains covariance normalization. No orbit-derived points.
"""
import numpy as np,csv,sys,os,ctypes as ct
from scipy.linalg import block_diag
from pathlib import Path
D=Path(__file__).resolve().parent
# The default archive is immutable. Every alternate clock/sample writes
# to separate output directories so it cannot contaminate previous fits.
SET=os.environ.get('GJ_PHASES','')
CLOCK=os.environ.get('GJ_CLOCK','native')
assert (not SET or SET.replace('_','').isalnum()) and CLOCK in ('native','mid','bary')
assert SET or CLOCK=='native'
SUFFIX=('_'+SET+'_'+CLOCK) if SET else ''
R=D/('phases'+SUFFIX);R.mkdir(exist_ok=True)
TAU=2.*np.pi;T0=60304.17635003472;YR=365.25;MJ=1047.35;AU=149597870700.
RAD=np.pi/180.;MAS=RAD/3600000.
M0=70.;PLX=173.574
ref=np.array([12.1346,.2317,31.8,2.3,211.,.0716,M0,.470])
def orbit(v,t,plx=PLX):
    # Relative orbit Bb minus Ba, +east, +north, +away.
    p,e,i,w,O,tau,m,f=v[:8]
    i*=RAD;w*=RAD;O*=RAD
    a=(m/MJ*(p/YR)**2)**(1./3.)
    M=TAU*((np.asarray(t)-T0)/p-tau)
    E=M+e*np.sin(M)
    for _ in range(6):
        E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    c=np.cos(E);s=np.sin(E);B=np.sqrt(1.-e**2)
    x=a*(c-e);y=a*B*s
    U=np.cos(w)*x-np.sin(w)*y;V=np.sin(w)*x+np.cos(w)*y
    east=(np.sin(O)*U+np.cos(O)*np.cos(i)*V)*plx
    north=(np.cos(O)*U-np.sin(O)*np.cos(i)*V)*plx
    vel=AU/86400.*TAU/p*a*np.sin(i)*(B*c*np.cos(w)-s*np.sin(w))/(1.-e*c)
    return np.stack([east,north,vel],-1)
def read(fn):
    with open(fn) as f:return list(csv.DictReader(f))
def write(fn,rows):
    with open(R/(fn+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for row in rows for k in row)));w.writeheader();w.writerows(rows)
def loadrv():
    rows=read(D.parent/'inputs'/'gl229_double.csv')
    t=np.array([float(r['mjd']) for r in rows])
    y=np.array([[float(r[k]) for k in ('Ba','Bb')] for r in rows]);err=np.array([[float(r[k]) for k in ('eBa','eBb')] for r in rows])
    assert np.array_equal(y[0],[8070.,-7510.])
    return t,y,err
def rv_ll(vel,f,j,common=0.,shared=0.,return_resid=False):
    # Model v_Ba = wide + reflex - f v_rel. The pair shares a single
    # additive offset marginalized with a flat prior.
    pred=vel[:,None]*np.array([-f,1.-f])+np.broadcast_to(common,(len(vel),))[:,None]
    z=rv_y-pred
    inv=1./(rv_e**2+j*j)
    v=inv/(1.+shared**2*inv.sum(1)[:,None])
    off=np.sum(z*v)/np.sum(v);y=z-off
    q=inv*y*y
    h=(inv*y).sum(1)
    chi=q.sum()-np.sum(shared**2*h*h/(1.+shared**2*inv.sum(1)))
    det=-np.log(inv).sum()+np.log1p(shared**2*inv.sum(1)).sum()+np.log(v.sum())
    if return_resid:return y,off,chi,det
    return -.5*(chi+det)
tr,rv_y,rv_e=loadrv()
def wrap(x):return x-360.*np.rint(x/360.)
def reference_code(data,uv,xy,c):
    phase=-TAU*MAS*(uv@xy)/data[:,0,None]
    va=np.arctan2(c*np.sin(phase),1.+c*np.cos(phase))/RAD
    theory=va@TRI.T
    raw=wrap(data[:,1:5]-theory)
    P=data[:,5:17].reshape(-1,3,4)
    return (P@raw[...,None])[...,0]
TRI=np.array([[1,-1,0,1,0,0],[1,0,-1,0,1,0],[0,1,-1,0,0,1],[0,0,0,1,-1,1]],float)
U0=np.linalg.svd(TRI)[0][:,:3]
def whiten(data,xyz,jitter,corr,dense=False):
    L=data[:,17:20]+jitter**2
    V=data[:,20:29].reshape(-1,3,3)
    y=(V.swapaxes(1,2)@xyz[...,None])[...,0]
    z=(V@(y/np.sqrt(L))[...,None])[...,0]
    if dense:
        H=(V*np.sqrt(L)[:,None,:])@V.swapaxes(1,2)
        F=block_diag(*H)
        C=F@np.kron((1.-corr)*np.eye(len(L))+corr,np.eye(3))@F.T
        sign,ld=np.linalg.slogdet(C);assert sign>0
        chi=xyz.ravel()@np.linalg.solve(C,xyz.ravel())
        return chi,ld
    n=len(L)
    det=np.log(L).sum()+3.*((n-1)*np.log(1.-corr)+np.log1p((n-1)*corr))
    chi=(np.sum(z*z)-corr/(1.+(n-1)*corr)*np.sum(z.sum(0)**2))/(1.-corr)
    return chi,det
def getarray(start=False,mode='three',low=2.025,high=2.15):
    base='closures'+('_'+SET if SET else '')+'.npz'
    with np.load(D/base,allow_pickle=False) as f:info=dict(f)
    n=len(info['tm']);assert (22<=n<=36) if SET else n==22
    assert np.allclose(info['T'],TRI)
    ts=info['t0' if start else ('bary' if CLOCK=='bary' else 'tm')]
    rec=[]
    for i in range(n):
        wl=info['wave'][i]
        x=[]
        for k in np.where((wl>1.e-6*low)&(wl<1.e-6*high))[0]:
            err=info['err'][i,:,k];y=info['phi'][i,:,k];valid=info['good'][i,:,k]
            use=np.flatnonzero(valid)
            if mode=='four' and len(use)!=4:continue
            if mode=='drop4':use=use[use!=3]
            if mode=='strict':use=use[err[use]<45.]
            if len(use)<3:continue
            P=np.zeros((3,4));P[:,use]=np.linalg.pinv(U0[use])
            assert np.allclose(P@U0,np.eye(3))
            # Work in degrees. The arbitrary orientation of the kernel
            # basis cancels in the whitened spectral covariance.
            C=(TRI@TRI.T/3.)[np.ix_(use,use)]
            C=(P[:,use]*err[use])@C@(P[:,use]*err[use]).T
            q,F=np.linalg.eigh(C)
            assert q.min()>0
            x.append(np.r_[wl[k],np.where(valid,y,0.),P.ravel(),q,F.ravel()])
        assert len(x)>10,(i,len(x))
        rec.append(np.array(x))
    return rec,info['uv'].astype(float),ts,info['epoch'].astype(int)
def initial():
    a,b,t,e=getarray()
    x=orbit(ref,t);z=orbit(ref,tr)[:,2]
    print('RV differences',np.round(rv_y[:,1]-rv_y[:,0]-z,1),flush=True)
    tests=[]
    for sign in [1.,-1.,0.]:
        q=[]
        for i,d in enumerate(a):
            res=reference_code(d,b[i],x[i,:2]*sign,.47)
            c,l=whiten(d,res,3.,.04)
            c0,l0=whiten(d,res,3.,.04,True)
            assert abs(c-c0)<1.e-6 and abs(l-l0)<1.e-6
            q.append(c)
            tests.append(dict(obs=i,epoch=e[i],mjd=t[i],start_sign=sign,n_lambda=len(d),
                east=x[i,0],north=x[i,1],chi=c,ld=l,err_chi=c-c0,err_ld=l-l0,
                rms=np.sqrt((res*res).mean())))
        print('CP',sign,np.round(np.bincount(e,weights=q),1),sum(q),flush=True)
    print('channels',np.bincount(e,weights=[len(h) for h in a]))
    write('initial',tests)
if __name__=='__main__':initial()
