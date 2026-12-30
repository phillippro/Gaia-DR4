"""Position cross-check in the pipeline NIRSpec IFU cube, not a flux extraction."""
from fetch import *
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d,map_coordinates,gaussian_filter
from scipy.optimize import least_squares,minimize
import numpy as np,warnings
def read():
    with fits.open(DATA/NIR) as a:
        h=a[1].header
        assert np.allclose([h['PC1_1'],h['PC2_2'],h['PC1_2'],h['PC2_1']],[-1,1,0,0])
        assert np.allclose([h['CDELT1']*3.6e6,h['CDELT2']*3.6e6],[100,100],rtol=1.e-6)
        w=h['CRVAL3']+(np.arange(len(a[1].data))+1-h['CRPIX3'])*h['CDELT3']
        z=a[1].data.copy().astype('f');dq=a['DQ'].data
        e=a['ERR'].data.copy().astype('f')
        z[((dq&1)!=0)|(~np.isfinite(z))|(~np.isfinite(e))|(e<=0.)]=np.nan
        return w,z,e
def centers(z,seed=(16.5,36.4),rmin=3.,rmax=10.5,metric='log',mask=True):
    y,x=np.indices(z.shape);x0,y0=seed
    good=(z>0)&np.isfinite(z);r=np.hypot(x-x0,y-y0)
    A=good&(r>rmin)&(r<=rmax)
    if mask:A&=np.hypot(x-27,y-29)>3.5
    # Compare opposite PSF wings. Exclude saturated central pixels and the companion.
    im=np.log(np.maximum(1.,np.nan_to_num(z))) if metric=='log' else np.sqrt(np.maximum(0.,np.nan_to_num(z)))
    im=np.where(good,im,0.)
    y,x=y[A],x[A];c=im[y,x]
    def loss(p):
        xp,yp=2*p[0]-x,2*p[1]-y
        a=map_coordinates(im,[yp,xp],order=1)
        wt=map_coordinates(good.astype(float),[yp,xp],order=1)
        b=(wt>.99)
        if mask:b&=np.hypot(xp-27,yp-29)>3.5
        if b.sum()<.4*len(b):return 1.e6
        return np.mean(np.minimum(abs(a[b]-c[b]),1.1 if metric=='log' else 100.)**2)
    fit=minimize(loss,seed,method='Nelder-Mead',options={'xatol':1.e-5})
    return fit.x,fit.fun
def clean(w,z,e,lo=4.03,hi=5.24,sigma=10.):
    mask=(lo<=w)&(w<hi)
    y=z[mask,20:47,7:42].astype(float)
    err=e[mask,20:47,7:42].astype(float)
    keep=np.isfinite(y[:,6:13,17:24]).mean((1,2))>.8
    y=y[keep];err=err[keep]
    ok=np.isfinite(y);use=ok.mean(0)>.80
    gauss=lambda v:gaussian_filter1d(v,sigma,axis=0,mode='nearest')
    den=gauss(ok.astype(float));continuum=gauss(np.nan_to_num(y))/np.maximum(.01,den)
    res=np.where(ok,y-continuum,0.)
    Y,X=np.indices(use.shape);X=X+7;Y=Y+20
    stable=use&(np.hypot(X-17,Y-36)>3)&(np.hypot(X-27,Y-29)>3.5)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        flux=np.nanmedian(continuum,axis=0)
        scale=np.nanmedian(abs(np.where(ok,res,np.nan)),axis=0)*1.4826
        unc=np.nanmedian(err,axis=0)
    scale=np.nan_to_num(scale,nan=1.e10);unc=np.nan_to_num(unc,nan=1.e10)
    res=np.clip(res,-scale*8.,scale*8.)
    # Regress global stellar/common spectral components. Region around B excluded.
    A=res[:,stable]/np.maximum(scale[stable],1.e-7)
    q,A0=np.linalg.eigh(A.T@A)
    U=np.linalg.qr(A@A0[:,-8:])[0]
    F=res.reshape(len(res),-1)
    F-=U@(U.T@F)
    return res,scale,unc,flux,X,Y,use
def detect(data,trial=(27.,29.),nPC=0):
    r,s,e,flux,X,Y,use=data
    distance=np.hypot(X-trial[0],Y-trial[1])
    mask=(distance<4.5)&use
    # Empirical local spectral principal component is used only to locate a band-limited source.
    # There is no claim of independent spectral significance.
    f=r[:,mask]
    scale=np.maximum(s[mask],1.e-5)
    fs=f/scale
    val,v=np.linalg.eigh(fs.T@fs)
    t=fs@v[:,-1-nPC];t=t/np.linalg.norm(t)
    m=r.reshape(len(t),-1).T@t
    m=m.reshape(X.shape)
    sign=np.sign(np.nanmean(m[distance<=1.7]))
    return m*sign,val[-1:-5:-1]/len(t)
def evaluate():
    w,z,e=read()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for lo,hi in [(3.02,3.38),(3.75,3.98),(4.03,4.45),(4.45,4.82),(4.82,5.24),(4.03,5.24)]:
            im=np.nanmedian(z[(w>=lo)&(w<hi)],0)
            c=[centers(im,rmin=a,rmax=b)[0] for a,b in [(3.,9.),(4.,10.),(5.,12.)]]
            print(lo,np.round(np.ravel(c),3),end=' ',flush=True)
            t=clean(w,z,e,lo,hi)
            m,d=detect(t)
            _,s,u,F,X,Y,use=t
            keep=(np.hypot(X-27,Y-29)<4.5)&use
            a,b=np.unravel_index(np.argmax(np.where(keep,m/s,-1.e9)),s.shape)
            print(np.round(d,1),X[a,b],Y[a,b],round(m[a,b]/s[a,b],2))
            if hi==5.24:print(np.round(m[6:13,17:24]/s[6:13,17:24],2))
if __name__=='__main__':evaluate()

