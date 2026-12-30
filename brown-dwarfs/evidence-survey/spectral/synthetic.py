"""Model-template check of the CD-35 B velocities. No velocities or periods as input.

All epochs use precisely the same lines from an external spectrum. The global
velocity is only a search centre. Per-segment constants absorb inaccuracies
of laboratory and model wavelengths. Uncertainties are conditional, not a
replacement for a statistical model of night, detector and time correlations.
"""
from disjoint import C,D,save,load
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
import numpy as np
import csv,sys,hashlib
from functools import lru_cache
@lru_cache(None)
def tpl(teff=1800,vsini=9.6,limb=.6,sigma=1.25):
    a=np.load(D/'cifist_h.npz')[str(teff)]
    assert hashlib.sha256(np.ascontiguousarray(a,dtype='<f8').tobytes()).hexdigest()==next(
        r['nm_flux_hash'] for r in csv.DictReader(open(D/'svo.csv')) if int(r['temperature'])==teff)
    x=C*np.log(a[:,0])
    dv=.4;v=np.arange(x[0]+1.,x[-1]-1.,dv)
    y=CubicSpline(x,a[:,1])(v)
    # Rigid spherical rotation with linear limb darkening, followed by an
    # instrument kernel. Laboratory line errors remain a nuisance parameter.
    t=dv*np.arange(-45,46)/vsini
    g=np.maximum(1.-t*t,0.)
    k=2*(1-limb)*np.sqrt(g)+.5*np.pi*limb*g
    y=gaussian_filter1d(np.convolve(y,k/k.sum(),mode='same'),sigma/dv)
    d=y/gaussian_filter1d(y,55./dv)-1
    return CubicSpline(v,d,extrapolate=False)
def pixels(data,berv,cut=.90,ncos=17):
    lam,y,err,good,tr,slope=data
    if lam.min()<=0:return
    x=C*np.log(lam)+C*np.log1p(berv/C)
    sel=(good>0)&(tr>cut)&(abs(slope)<.07)&(y>0)&(err>0)&(y<2.5)
    if sel.sum()<200:return
    # Joint fit of an unpenalized smooth continuum on the surviving pixels.
    # Correct both flux AND the error, include weak telluric/model floors.
    f=y[sel]/tr[sel]
    w=1./((err[sel]/tr[sel])**2+(.012+.22*abs(1.-tr[sel]))**2+.036**2)
    basis=np.cos(np.pi*((x[sel]-x[0])/np.ptp(x))[:,None]*np.arange(ncos+1))
    return x[sel],f,w,basis
def grid():
    hd,cal,x=load()
    S=tpl();vs=np.arange(-144.,159.,2.)
    out=[]
    for h in range(21):
        p=np.zeros(len(vs));n=0.
        for i,z in enumerate(hd):
            if z['snr']<6.:continue
            u=pixels(x[i,h],z['bary'])
            if not u:continue
            a,f,w,A=u
            Q=np.linalg.qr(A*np.sqrt(w[:,None]),mode='reduced')[0]
            r=f*np.sqrt(w)
            g=(r-Q@(Q.T@r))*np.sqrt(w)
            # At this stage we only want the absolute peak to a few km/s.
            T=S(a[:,None]-vs)
            p+=g@T
            n+=len(a)
        for j,v in enumerate(vs):out.append(dict(h=h,pixels=int(n),v=v,peak=p[j]))
        print(h,int(n),vs[p.argmax()],round(p.max(),1),flush=True)
    save('bt_grid.csv',out)
if __name__=='__main__' and 'grid' in sys.argv:grid()

VREF=120.0  # Maximum of the summed grid CCF, rounded. No absolute RV claimed.
def fit(u,S,start=0.,inject=0.):
    x,f,w,X=u
    w0=w.copy()
    v=start;amp=.75
    for it in range(12):
        a=x-VREF-v+inject
        g=S(a);der=-S(a,1)
        A=np.column_stack([X,g,der])
        ATW=A.T*w
        N=ATW@A;V=np.linalg.pinv(N,rcond=1.e-9,hermitian=True)
        b=V@(ATW@f)
        if (abs(1.-(V@N)[-1,-1])>.00001 or abs(1.-(V@N)[-2,-2])>.00001 or b[-2]<.05):return
        r=f-A@b
        w=w0/(1.+w0*r*r/16.)
        dv=np.clip(b[-1]/b[-2],-3.,3.)
        v+=dv
        if abs(dv)<.0003 and it>=4:break
    rms=np.sqrt(np.sum(w*r*r)/(len(f)-len(b)))
    e=np.sqrt(V[-1,-1])/b[-2]*max(1.,rms)
    if abs(v)>15. or not .005<e<15.:return
    return dict(shift=v,shift_err=e,amp=b[-2],significance=b[-2]/np.sqrt(V[-2,-2]),resid=rms,
                last_dv=dv,pixels=len(x),niter=it+1)
settings={'BT':(1800,9.6,.90),'BT17':(1700,9.6,.90),'BT19':(1900,9.6,.90),
          'BT97':(1800,9.6,.97),'BT78':(1800,9.6,.78),'BTspin':(1800,10.61,.90)}
def run(tag):
    T,vsini,trans=settings[tag]
    hd,cal,x=load()
    S=tpl(T,vsini)
    out=[]
    for h in range(21):
        block=[]
        for i,z in enumerate(hd):
            if z['snr']<6.:continue
            u=pixels(x[i,h],z['bary'],trans)
            if not u:continue
            c=cal[h,i]
            a=fit(u,S)
            if not a:continue
            row=dict(index=i,h=h,template=0,date=z['date'],season=1 if z['t']<2460500 else 2 if z['t']<2460900 else 3,
                     trans=trans,teff=T,vsini=vsini,berv=z['bary'],cal_se=float(c['shift_se']),
                     snr=float(c['snr']),**a)
            if tag=='BT':
                left=fit(u,S,a['shift'],-.25);right=fit(u,S,a['shift'],+.25)
                if left and right:row['response']=(right['shift']-left['shift'])/.5
            out.append(row);block.append(a)
        if block:
            est=lambda k:round(np.median([r[k] for r in block]),3)
            print(h,len(block),*(est(k) for k in ('shift','shift_err','amp','resid','significance')),flush=True)
    save('measure_'+tag+'.csv',out)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg in settings:run(arg)
