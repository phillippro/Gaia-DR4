"""CRIRES+ standard-star and sky calibration independent of binary RVs.
Fit smooth wavelength corrections on 10 Lep, test residuals on A and B.
"""
from inputs import *
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.interpolate import CubicSpline
INDEX=read(D/'index.csv')
E=np.array([int(r['epoch']) for r in INDEX]);ROLE=np.array([r['role'] for r in INDEX])
BERV=np.array([float(r['berv']) for r in INDEX])
T=np.array([float(r['t']) for r in INDEX])
REL=np.array([float(r['rel']) for r in INDEX])
npix=2048
t=np.linspace(-1.,1.,npix)
basis=np.polynomial.chebyshev.chebvander(t,3)
def smooth(v,s=8.):return gaussian_filter1d(v,s,mode='nearest',truncate=3.5)
def detrend(y,mask,s=8.):
    a=np.where(mask,y,0.)
    return a-np.where(mask,smooth(a,s)/np.maximum(.1,smooth(mask.astype(float),s)),0.)
def clean(y,e):
    good=(e>0)&(y>0)&np.isfinite(y+e)&(abs(t)<.967)
    good&=abs(y-median_filter(y,5))<.75
    good&=(e<4.*np.median(e[good]))
    cont=smooth(np.where(good,y,0.),35.)/np.maximum(smooth(good.astype(float),35.),.10)
    good&=(cont>.20)
    den=np.maximum(.20,cont)
    return y/den,e/den,good
def sky(a,w):
    cond=(a['skyx']>w.min()-55.)&(a['skyx']<w.max()+55.)
    x=a['skyx'][cond];step=np.median(np.diff(x))
    wet=np.maximum((a['wet'][cond].astype(float)-a['dry'][cond])/4.5,0.)
    dry=np.maximum(a['dry'][cond].astype(float)-.5*wet,0.)
    def transmission(d,z,h):return smooth(np.exp(-dry*d-wet*z),h/step)
    return x,transmission
def assess(res,mask):
    y,t=res
    a=detrend(y,mask);b=detrend(t,mask)
    return np.corrcoef(a[mask],b[mask])[0,1],np.median(abs((a-b)[mask]))*1.4826
def calibrate_std(a,x,s,j):
    z,transmission=sky(a,x)
    y,e,ok=clean(a['flux'][s,j].astype(float),a['error'][s,j].astype(float))
    trial=np.arange(-28.,28.01,.4)
    v=np.interp(x[None,:]+trial[:,None],z,transmission(1.3,2.,1.2))
    c=ok*detrend(y,ok)
    merit=(v-1.)@c
    q0=np.array([trial[merit.argmax()],0.,0.,0.,1.2,2.,1.3])
    def pred(q):
        xc=x+basis@q[:4]
        val=np.interp(xc,z,transmission(*q[4:]))
        return xc,val
    def residual(q):
        xc,val=pred(q)
        return np.r_[detrend(y-val,ok)[ok]/np.maximum(.012,e[ok]),
                (q-[0.,0.,0.,0.,1.3,2.,1.27])/[6.,2.,1.,.6,.55,5.,.38]]
    b=least_squares(residual,q0,loss='soft_l1',bounds=([-35.,-6.,-5.,-4.,.22,.01,.6],[35.,6.,5.,4.,3.,22.,2.6]),
                    max_nfev=75,diff_step=4.e-6,x_scale='jac')
    xp,yp=pred(b.x);r,sig=assess((y,yp),ok)
    unc=np.sqrt(np.maximum(0.,np.diag(np.linalg.pinv(b.jac.T@b.jac))))
    d=dict(sky_r=r,sky_scatter=sig,n=int(ok.sum()),std_v=b.x[0],std_err=unc[0],std_v1=b.x[1],std_v2=b.x[2],
           std_v3=b.x[3],dry=b.x[4],wet=b.x[5],sigma=b.x[6],std_fev=b.nfev,ok=int(b.success))
    return b.x,d
def calibrate_target(a,x,i,j,q):
    z,transmission=sky(a,x)
    y,e,g=clean(a['flux'][i,j].astype(float),a['error'][i,j].astype(float))
    x0=x+basis@q[:4]
    sigma=.035 if ROLE[i]=='A' else .115
    prior=.5 if ROLE[i]=='A' else .55
    def pred(p):
        xp=x0+p[0]+p[1]*t
        tp=np.interp(xp,z,transmission(p[2],p[3],q[6]))
        return xp,tp
    def residual(p):
        xx,yy=pred(p)
        return np.r_[detrend(y-yy,g)[g]/np.maximum(sigma,e[g]),(p-[0.,0.,q[4],q[5]])/[prior,.16,.42,3.]]
    b=least_squares(residual,np.r_[0.,0.,q[4:6]],loss='soft_l1',bounds=([-2.,-.7,.2,.01],[2.,.7,3.,22.]),
                    max_nfev=42,diff_step=4.e-6,x_scale='jac')
    xx,yy=pred(b.x);r,sig=assess((y,yy),g)
    unc=np.sqrt(np.maximum(0.,np.diag(np.linalg.pinv(b.jac.T@b.jac))))
    dd=dict(delta=b.x[0],delta_s=b.x[1],delta_err=unc[0],gas=b.x[2],water=b.x[3],corr=r,scatter=sig)
    return b.x,dd
def fit(task):
    tag,seg=divmod(task,6)
    with np.load(D/('order%d.npz'%tag)) as z:a=dict(z)
    wave=a['cf'][:,seg]@np.polynomial.chebyshev.chebvander(t,7).T
    rows=[]
    for ep in range(9):
        std=np.flatnonzero((E==ep)&(ROLE=='tell')).item()
        q,r=calibrate_std(a,wave[std],std,seg)
        print(ep,'std',q,r['sky_r'],flush=True)
        for i in np.where((E==ep)&(ROLE!='tell'))[0]:
            p,d=calibrate_target(a,wave[i],i,seg,q)
            row=dict(id=i,epoch=ep,standard=std,role=ROLE[i],segment=a['segments'][seg],**r,**d)
            rows.append(row)
    write('sky_%02d'%task,rows)
if __name__=='__main__':fit(int(sys.argv[1]))

