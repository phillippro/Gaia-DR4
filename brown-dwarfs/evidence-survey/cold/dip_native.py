"""Native-cadence stellar, sky and instrument light curves at J1316.

Retain separate FFI and target pixel samples. Train stellar and pointing
terms away from *both* candidate windows. No removal of negative excursions.
"""
from ffi_map import *
from ffi_pack import CASES
from dip_external import trial
from scipy.linalg import lstsq
NAT=OUT/'native'
START={15:[1711.35947,1724.93585],22:[1899.30103,1913.56769],
       75:[3339.77956,3353.76566],76:[3367.69136,3381.59413]}
def events(s,t,margin=1.25):
    for lab,(p,e,d,ig)in trial().items():
        for n in range(int(np.floor((t[0]-margin-e)/p)),int(np.ceil((t[-1]+margin-e)/p))+1):
            c=e+n*p
            if t[0]-margin<c<t[-1]+margin:yield lab,n,c,d,ig
def basis(t,dt,Z,quiet,style):
    v=(t-t.min())/np.ptp(t)
    X=[np.ones(len(t)),v,v*v,v**3]
    for j in np.flatnonzero(np.diff(t)>.42):
        if j>24 and j<len(t)-25:X.append((t>t[j]).astype(float))
    if style not in ('time','stellar'):
        z=Z.copy();z=(z-np.median(z[quiet],0))/np.maximum(mad(z[quiet]),1.e-8)
        X.extend(z.T)
        X.extend([z[:,0]**2,z[:,1]**2,z[:,0]*z[:,1]])
    if style!='time':
        for name,p in NAMES.items():
            if style=='single'and name!='rot':continue
            for j in range(1,5 if name=='rot'else 2):
                a=2.*np.pi*j*(t-2500.)/p
                X.extend([np.sin(a),np.cos(a)])
    if style!='raw':
        step=1.35 if style=='fast' else 2.4
        X.extend([np.maximum(0.,v-a)**3 for a in np.arange(step,np.ptp(t)-.4,step)/np.ptp(t)])
    M=np.column_stack(X)
    return M/np.maximum(np.linalg.norm(M[quiet],axis=0),1.e-8)
def train(t,dt,Y,Z,quiet,style):
    M=basis(t,dt,Z,quiet,style)
    y=Y-np.median(Y[quiet],axis=0)
    wt=np.ones_like(y)
    for i in range(3):
        if i:
            wt=np.minimum(1.,3.5*np.maximum(mad(r[quiet]),1.e-8)/np.maximum(abs(r),1.e-8))
        # Use a shared basis but separate robust weights per light curve.
        w=wt**.5
        r=np.empty_like(y)
        for j in range(y.shape[1]):
            a=w[quiet,j];A=M[quiet]*a[:,None]
            b,_,k,_=lstsq(A,y[quiet,j]*a,cond=2.e-8,lapack_driver='gelsy')
            r[:,j]=y[:,j]-M@b
    return r,k
def read(root,sec,mode,eph):
    q=observe(root,sec,mode,eph)
    tag='w33_'+str(sec)
    tt,dt,_=timing('w33',sec,eph)
    off=np.interp(q.t,tt[:,0],tt[:,1]-tt[:,0])
    t=q.t+off
    assert max(abs(off))*86400.<.12
    # Reconstruct the comparison-star channel from the native pixels.
    R,sv,v=projector(q.H,q.sigma)
    Y=q.y-np.median(q.y,axis=0)
    est=Y@R.T;resid=Y-est@q.H.T
    X=np.c_[est[:,:4],est[:,0]+est[:,2]]
    xn=['A','B','C','D','H'];Z=q.z
    if mode=='TP':
        with np.load(TP/f'flux_{tag}.npz')as g:
            i=np.searchsorted(g['t'],q.t)
            assert max(abs(g['t'][i]-q.t))==0.
            y=g['f'][i,:]
            X=np.c_[X,y[:,4],y[:,5]]
            xn+=['sap','pdc']
    else:
        i=np.searchsorted(tt[:,0],q.t)
        assert max(abs(tt[i,0]-q.t))==0.
        with np.load(WORK/f'flux_{tag}_full.npz')as g:y=g['y'][i]
        for cs in CASES[1:]:
            with np.load(WORK/f'flux_{tag}_{cs}.npz')as g:
                alt=g['y'][i,1];good=g['keep'][i]
                assert np.all(np.isfinite(alt))
                X=np.c_[X,alt];xn+=['B_'+cs]
    yz=X[:,:3]-y[:,:3]
    test=np.ptp(yz,axis=0).max()
    assert test<1.e-4,test
    # Negative values indicate a decrease, including for the sky.
    sky=np.c_[est[:,-8:],np.sqrt(np.mean((resid/q.sigma)**2,axis=1))]
    sn=['sky','skyX','skyY','dx','dy','scaleX','scaleY','shear','scatter']
    quiet=np.ones(len(t),bool);dates=[]
    for lab,n,c,d,ig in events(sec,t):
        q1=abs(t-c)
        quiet&=q1>.18
        keep=q1<d/2.
        starts=START.get(sec,[])
        after=max([f for f in starts if f<c],default=None)
        dates.append(dict(sector=sec,source=mode,name=lab,cycle=n,btjd=c,n=sum(keep),
               coverage=q.dt*sum(keep)/d,min_h=min(q1)*24.,dt=q.dt*86400.,before=sum((t>c-.5)&(t<c-.13)),
               after=sum((t<c+.5)&(t>c+.13)),orbit_start=after or '',elapsed_d=c-after if after else ''))
    h=dict(t=t,dt=q.dt,labels=xn+sn,quiet=quiet,base=np.c_[X,sky],flux=q.flux,offset=off)
    sk,k=train(t,q.dt,sky,Z,quiet,'time')
    for style in ('stellar','motion','fast','single'):
        r,k=train(t,q.dt,X,Z,quiet,style)
        h[style]=np.c_[r,sk]
    rates=q.H[:,:4].T@q.ap
    b=dict(sector=sec,source=mode,total=q.n,used=len(t),train=sum(quiet),dt=q.dt*86400.,
           first=t[0],last=t[-1],sigma_B=mad(h['motion'][quiet,1]),diff_B=mad(np.diff(h['motion'][:,1]))/np.sqrt(2.),
           signal_B=q.flux[1],check=test,max_abs_s=max(abs(off))*86400.,ap_B=rates[1],ap_A=rates[0])
    print(mode,sec,len(t),sum(quiet),round(test,8),np.round([b['sigma_B'],b['diff_B'],b['signal_B']],3),flush=True)
    np.savez_compressed(NAT/f'data_{mode}_{sec}.npz',**h)
    return b,dates
def main(path):
    NAT.mkdir(exist_ok=True)
    d=[];a=[];eph=ephemeris()
    for s in [15,22,48,49,75,76]:
        for mode in (['FFI']if s in (48,49)else ['FFI','TP']):
            x,y=read(path,s,mode,eph);d.append(x);a.extend(y)
    save(NAT/'sectors.csv',d);save(NAT/'events.csv',a)
if __name__=='__main__':main(Path(sys.argv[1]))

