"""Fit the two HST sources simultaneously with a spatially interpolated ePSF.
No orbital displacement is used to center or fit the peaks. Component naming
uses the published quadrant before 2017 and positive east afterwards.
"""
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares
import io,numpy as np,warnings,csv,hashlib,sys
from functools import lru_cache
warnings.simplefilter('ignore',FITSFixedWarning)
from likelihood import P,D,read,write,JD
from wfcfilter import HST as H,BAND,BLUE,EPS,PSFSHA
def frame(ra,dec):
    a,b=np.deg2rad([ra,dec])
    return np.array([-np.sin(a),np.cos(a),0]),np.array([-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)]),np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
ref=np.array(frame(162.3056478521532,-53.31760979528391)[:2])
@lru_cache(maxsize=1)
def library():
    raw=(H/EPS).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==PSFSHA
    # Archive file ends in LF following exactly one 56 by 101 by 101 HDU.
    assert len(raw)%2880==1 and raw[-1:]==b'\n'
    with fits.open(io.BytesIO(raw[:-1])) as f:
        h=f[0].header;data=f[0].data.astype(float).reshape(8,7,101,101)
        x=np.array([h['IPSFX%02d'%i] for i in range(1,8)])
        y=np.array([h['JPSFY%02d'%i] for i in range(1,9)])
    # The outer rim contains artificial -0.1 values in the published
    # array. They are not negative flux and must not enter the cubic
    # interpolator, including during evaluation at the other star.
    v,u=np.indices(data.shape[-2:]);r=np.hypot(u-50,v-50)/4.
    invalid=data<-.001
    assert invalid.any() and np.allclose(data[invalid],-.1)
    assert not invalid[:,:,r<12.].any()
    data[invalid]=0.
    return x,y,data
def spatial(h,x,y):
    a,b,z=library()
    x+=1.-h['LTV1'];y+=1.-h['LTV2']
    # UVIS2 below, UVIS1 above. Never interpolate across the inter-chip seam.
    j=(2-h['CCDCHIP'])*4
    x=np.clip(x,a[0],a[-1]);y=np.clip(y+512*j,b[j],b[j+3])
    i=np.clip(np.searchsorted(a,x)-1,0,5);j=np.clip(np.searchsorted(b,y)-1,j,j+2)
    u=(x-a[i])/(a[i+1]-a[i]);v=(y-b[j])/(b[j+1]-b[j])
    grid=(1.-v)*((1.-u)*z[j,i]+u*z[j,i+1])+v*((1.-u)*z[j+1,i]+u*z[j+1,i+1])
    ax=(np.arange(101)-50)*.25
    return RectBivariateSpline(ax,ax,grid.T,kx=3,ky=3)
def angle(w,p):
    ra,dec=w.all_pix2world(p,0).T
    xyz=np.array([frame(a,b)[2] for a,b in zip(ra,dec)])
    return ref@(xyz[1]-xyz[0])*3.6e6*180/np.pi
def one(d,w,g,p,stars,key):
    h=d[0].header
    a=d['SCI'].data;s=d['ERR'].data;dq=d['DQ'].data
    y,x=np.indices(a.shape);x+=h['XCROP'];y+=h['YCROP']
    r=np.hypot(x[...,None]-p[:,0],y[...,None]-p[:,1]).min(axis=2)
    mask=(r<{'core':3.25,'wing':6.25}.get(key,4.8))&(s>0)&np.isfinite(a+s)&((dq&~(4096+(48 if key=='hot' else 0)))==0)
    assert np.max(a[r<2.])<70000 and not (dq[r<1.3]&256).any()
    X,Y,A,E=[b[mask] for b in [x,y,a,s]]
    B=float(np.median(a[(r>16.)&(dq==0)]))
    assert len(X)>36
    sig=np.hypot(E,(.01 if key=='weighted' else .025)*np.maximum(0.,A-B))
    counts=7.e4 if BLUE else 3.e5
    def residual(t):
        dxs=t[:4].reshape(2,2);m=t[6]*100.
        u,v,b=t[7:]*.01
        if key=='fixed':u=v=b=0.
        if key=='focus':v=b=0.
        for shift,k,o,f in zip(dxs,stars,p,t[4:6]):
            x=X-o[0]-shift[0];y=Y-o[1]-shift[1]
            xi=x*(1.+u+v)+b*y;yi=y*(1.+u-v)+b*x
            # Never extrapolate the rectangular boundary into the other
            # component's core. Smoothly taper the outermost pixel.
            rad=np.hypot(xi,yi)
            taper=np.clip(12.-rad,0.,1.)
            q=np.maximum(0.,k.ev(xi,yi))*taper*taper*(3.-2.*taper)
            m=m+counts*f*q
        return np.r_[(A-m)/sig,t[7:]/[2.5,1.5,1.5],(t[6]*100-B)/50.]
    t0=np.r_[np.zeros(4),1.,1.,B/100.,0.,0.,0.]
    fit=least_squares(residual,t0,loss='soft_l1',f_scale=2.,max_nfev=180,ftol=1.e-9,xtol=1.e-9)
    assert fit.success and np.max(abs(fit.x[:4]))<1.3,(g['frame'],key,fit.message,fit.x)
    low,high=(.10,4.) if BLUE else (.35,2.)
    assert np.all((fit.x[4:6]>low)&(fit.x[4:6]<high)),(g['frame'],key,fit.x)
    pts=p+fit.x[:4].reshape(2,2);east,north=angle(w,pts)
    scatter=np.median(abs(fit.fun[:-4]))*1.4826
    return dict(frame=g['frame'],fit=key,east=east,north=north,de=east-g['ref_e'],dn=north-g['ref_n'],
        xA=pts[0,0],yA=pts[0,1],xB=pts[1,0],yB=pts[1,1],flux_A=fit.x[4]*counts,flux_B=fit.x[5]*counts,sky=100*fit.x[6],
        width=fit.x[7],oval=fit.x[8],xy=fit.x[9],loss=fit.cost,len=len(X),max_dq=int(np.max(dq[r<1.5])),
        max_count=int(np.max(a[r<1.5])),drizzle_flagged=int(((r<3.25)&((dq&4096)!=0)).sum()),res_scatter=scatter)
def measure(f,old):
    with fits.open(f) as d:
        assert all(t.verify_checksum()==1 for t in d)
        h=d[0].header;w=WCS(h,d)
        assert h['FILTER']==BAND
        name=h['ROOTNAME'].lower();mjd=.5*(h['EXPEND']+h['EXPSTART'])
        p=np.array([[h[a],h[b]] for a,b in [('XONE','YONE'),('XTWO','YTWO')]],float)
        a,b=angle(w,p)
        if name in old:
            q=old[name];e,n=float(q['east_mas']),float(q['north_mas'])
            assert abs(float(q['mjd_start'])-h['EXPSTART'])<1.e-7
            v=int(q['visit']);flip=e*a+n*b<0
        else:
            assert mjd>58000
            e,n=np.nan,np.nan;v=12+int(mjd>58500)+int(mjd>59000)
            flip=a<0
        if flip:p=p[::-1].copy()
        g=dict(frame=name,program=h['PROPOSID'],visit=v,orient=h['ORIENTAT'],chip=h['CCDCHIP'],
               mjd=mjd,t=Time(mjd,format='mjd',scale='utc').tcb.jd-JD,seconds=h['EXPTIME'],ref_e=e,ref_n=n,
               idc=h['WCSNAME'],date=h['DATE'],flc_sha=h['FLC_SHA'],stamp_sha=hashlib.sha256(f.read_bytes()).hexdigest(),
               url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/'+name+'_flc.fits')
        stars=[spatial(h,x,y) for x,y in p]
        results=[one(d,w,g,p,stars,k) for k in ('shape','fixed','focus','core','wing','weighted','hot')]
        return g,results
def run():
    old={r['frame']:r for r in read(D/'hst.csv') if r['band']==BAND}
    sets=[];fits=[]
    for f in sorted(H.glob('*q_flc.fits.gz')):
        g,a=measure(f,old)
        sets.append(g);fits.extend(a)
        print(g['frame'],g['visit'],np.round([a[0][x] for x in ['east','north','de','dn','res_scatter','max_dq']],3),flush=True)
    write(H/'observations.csv',sorted(sets,key=lambda g:g['mjd']))
    write(H/'measured.csv',fits)
if __name__=='__main__':run()

