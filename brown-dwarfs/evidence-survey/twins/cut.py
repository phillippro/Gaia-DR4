"""Extract small two-source cutouts from public MAST FLC images.
Keep distortion tables and full-chip pixel coordinates, no resampling.
"""
import csv,hashlib,sys,gzip,warnings
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
warnings.simplefilter('ignore',FITSFixedWarning)
from wfcfilter import BAND,BLUE,HST
D=HST
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for z in iter(lambda:f.read(2**20),b''):h.update(z)
    return h.hexdigest()
def cut(p,source_sha=None,limits=None,verify_only=False):
    hh=sha(p) if source_sha is None else source_sha
    with fits.open(p,memmap=False) as d:
        z=d[0].header
        assert z['ROOTNAME'].lower()+'_flc.fits'==p.name and z['FILTER']==BAND
        assert z['PCTECORR']=='COMPLETE'
        visit=(z['EXPSTART']+z['EXPEND'])/2
        t=Time(visit,format='mjd').jyear-2017.5
        # Search for a compact pair within 3.6 arcsec of its predicted barycenter.
        pos=[[162.30569-2.77*t/2150.,-53.31767+.35*t/3600.]]
        out=D/(p.stem+'.fits.gz');best=[]
        for h in d:
            if h.name!='SCI':continue
            w=WCS(h.header,d);x,y=w.all_world2pix(pos,0)[0]
            i,j=int(round(x)),int(round(y))
            if not (100<i<h.shape[1]-100 and 100<j<h.shape[0]-100):continue
            if limits is not None:
                x0,y0,x1,y1=limits[h.header['EXTVER']]
                assert x0<=i-100 and i+100<x1 and y0<=j-100 and j+100<y1
            i-=100;j-=100;a=h.section[j:j+201,i:i+201]
            v,u=np.nonzero((a==maximum_filter(a,7))&(a>(380 if BLUE else 7500)))
            score=[]
            for k,l in zip(u,v):
                if not(4<k<196 and 4<l<196):continue
                # The stellar centroid fitter rejects saturated cores. Mask
                # the same flag here so a saturated cosmic-ray streak cannot
                # masquerade as a brighter component (e.g. icmw08bvq).
                dq=d['DQ',h.header['EXTVER']].section[j+l-1:j+l+2,i+k-1:i+k+2]
                if a[l,k]>=70000 or np.any(dq&256):continue
                b=a[l-3:l+4,k-3:k+4]
                if b.sum()<a[l,k]*2.7:continue
                if BLUE:
                    # F606W images are longer and have fainter counts.
                    # Reject narrow streaks using the compact, two-dimensional core.
                    c=b[2:5,2:5]-np.median(a[::4,::4])
                    if np.min([c[:1].sum(),c[-1:].sum(),c[:,:1].sum(),c[:,-1:].sum()])<.14*c[1,1]:continue
                score.append((b.sum(),int(k+i),int(l+j)))
            score.sort(reverse=True)
            if len(score)<2:continue
            # Prefer the two brightest centroids if they make a resolved
            # pair. An isolated cosmic ray can outshine both stars. In that
            # case search the same peaks for the brightest eligible pair.
            # Never use residuals relative to a fitted binary orbit.
            pairs=[(s+t,xa,ya,xb,yb) for n,(s,xa,ya) in enumerate(score)
                   for t,xb,yb in score[n+1:] if 4<np.hypot(xa-xb,ya-yb)<48
                   and np.hypot(.5*(xa+xb)-x,.5*(ya+yb)-y)<50.]
            if not pairs:continue
            _,xa,ya,xb,yb=max(pairs)
            best.append((h,w,(xa,ya,xb,yb)))
        assert len(best)==1,(pos,len(best))
        h,w,peaks=best[0]
        xa,ya,xb,yb=peaks;i=(xa+xb)//2-54;j=(ya+yb)//2-54
        ext=h.header['EXTVER'];sub=w.to_fits(relax=True);m=sub[0].header
        for k in ('ROOTNAME','APERTURE','PROPOSID','EXPSTART','EXPEND','PAV3','EXPTIME','FILTER','PCTECORR','DATE','CAL_VER'):
            if k in z:m[k]=z[k]
        for k in ('CCDCHIP','ORIENTAT','WCSNAME','LTV1','LTV2','BUNIT'):
            if k in h.header:m[k]=h.header[k]
        m['XCROP']=i;m['YCROP']=j;m['FLC_SHA']=hh
        for k,v in zip(('XONE','YONE','XTWO','YTWO'),peaks):m[k]=v
        if limits is not None:
            x0,y0,x1,y1=limits[ext]
            assert x0<=i and i+109<=x1 and y0<=j and j+109<=y1
        for n in ('SCI','ERR','DQ'):
            sub.append(fits.ImageHDU(d[n,ext].section[j:j+109,i:i+109],name=n))
        tmp=D/(p.stem+'.tmp.fits.gz')
        sub.writeto(tmp,overwrite=True,checksum=True)
        with fits.open(tmp) as chk:
            assert all(a.verify_checksum()==1 for a in chk)
            w2=WCS(chk[0].header,chk)
            coords=np.mgrid[i:i+109,j:j+109].reshape(2,-1).T
            delta=np.max(abs(w.all_pix2world(coords,0)-w2.all_pix2world(coords,0)))*3.6e6
            assert delta<.001,delta
            for n in ('SCI','ERR','DQ'):
                np.testing.assert_equal(chk[n].data,d[n,ext].section[j:j+109,i:i+109])
        if verify_only:
            with fits.open(out) as first,fits.open(tmp) as last:
                assert first[0].header['FLC_SHA']==last[0].header['FLC_SHA']==hh
                for n in ('SCI','ERR','DQ'):np.testing.assert_equal(first[n].data,last[n].data)
                assert first[0].header['XCROP']==i and first[0].header['YCROP']==j
                p1=WCS(first[0].header,first);p2=WCS(last[0].header,last)
                np.testing.assert_allclose(p1.all_pix2world(coords,0),p2.all_pix2world(coords,0),rtol=0,atol=1.e-11)
            tmp.unlink()
        else:tmp.replace(out)
        print(p.name,z['EXPSTART'],peaks,round(delta,6),sha(out),flush=True)
    if '--release' in sys.argv:
        assert source_sha is None and sha(p)==hh and 'bd-evidence-20261224' in p.parts
        p.unlink()
if __name__=='__main__':
    for p in sys.argv[1:]:
        if p.endswith('_flc.fits'):cut(Path(p))

