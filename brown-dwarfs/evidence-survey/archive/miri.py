"""Independent measurement in pipeline-delivered, single-roll PSF-subtracted exposures.
CD-SIP is evaluated at the nominal 4QPM aperture reference pixel and at the source.
Coordinates refer to B relative to A. These are systematic checks, not official astrometry.
"""
from fetch import *
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter,maximum_filter,map_coordinates
import numpy as np,warnings
warnings.filterwarnings('ignore',category=FITSFixedWarning)
def xy2sky(w,x,y,x0,y0):
    a,b=w.all_pix2world(x,y,0)
    a0,b0=w.all_pix2world(x0,y0,0)
    return np.array([(a-a0)*np.cos(np.deg2rad(b0)),b-b0])*3.6e6
def sky2xy(w,e,n,x0,y0):
    a0,b0=w.all_pix2world(x0,y0,0)
    return w.all_world2pix(a0+e/3.6e6/np.cos(np.deg2rad(b0)),b0+n/3.6e6,0,tolerance=1.e-7)
def gfit(z,xc,yc,sig,rad=5,order=1,free=True,robust=True):
    y,x=np.indices(z.shape);take=(x-xc)**2+(y-yc)**2<rad**2
    take&=np.isfinite(z)
    x=x[take]-xc;y=y[take]-yc;q=z[take]
    if len(q)<12:raise ValueError('empty aperture')
    M=np.array([np.ones(len(x)),x,y,x*x,x*y,y*y])[:[1,3,6][order]]
    def model(p):
        u,v,r=p
        B=np.exp(-.5*((x-u)**2+(y-v)**2)/r**2)
        return B
    p=[0.,0.,sig]
    A=np.vstack([model(p),M]).T
    b=np.linalg.lstsq(A,q,rcond=None)[0]
    s=max(.01,np.median(abs(A@b-q))*1.4826)
    def f(v):return (model(v[:3])*v[3]+v[4:]@M-q)/s
    d=.42 if free else .00001
    low=[-2.,-2.,sig*(1-d),-np.inf]+[-np.inf]*len(M)
    high=[2.,2.,sig*(1+d),np.inf]+[np.inf]*len(M)
    out=least_squares(f,np.r_[p,b],bounds=(low,high),loss='soft_l1' if robust else 'linear',max_nfev=150)
    x,y,r,amp=out.x[:4]
    return xc+x,yc+y,amp,r,s*np.std(out.fun)
def get(i):
    with fits.open(DATA/PSFS[i]) as f:
        h=f['SCI'].header;w=WCS(h,naxis=2)
        ints=f['SCI'].data.astype(float)
        x0,y0=h['CRPIX1']-1,h['CRPIX2']-1
        bad=(f['DQ'].data&1)>0
        ints[bad]=np.nan
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            z=np.nanmedian(ints,axis=0)
        return dict(z=z,ints=ints,w=w,x0=x0,y0=y0,sig=[1.36,1.47,1.94][i%3],filter=f[0].header['FILTER'],
                    roll=i//3+1,time=f[0].header['EXPSTART']*.5+f[0].header['EXPEND']*.5)
def diagnostic(i):
    d=get(i);z=d['z'];w=d['w'];x0,y0=d['x0'],d['y0'];s=d['sig']
    Y,X=np.indices(z.shape);r=np.hypot(X-x0,Y-y0)
    v=gaussian_filter(np.nan_to_num(z),s)-gaussian_filter(np.nan_to_num(z),4*s)
    y,x=np.where((maximum_filter(v,5)==v)&(r>9)&(r<17))
    results=[]
    for j in np.argsort(-v[y,x])[:6]:
        a,b=xy2sky(w,x[j],y[j],x0,y0)
        results.append((round(a),round(b),round(v[y[j],x[j]],1)))
    print(i,results,flush=True)
    xc,yc=sky2xy(w,-1040.,-885.,x0,y0)
    vals=gfit(z,xc,yc,s,rad=3.7*s)
    print('  ',np.round(xy2sky(w,*vals[:2],x0,y0),2),np.round(vals[2:],2))
if __name__=='__main__':
    for i in range(6):diagnostic(i)

