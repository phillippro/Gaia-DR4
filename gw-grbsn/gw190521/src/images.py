"""Independent checks of Gaia transit errors, detector consistency and r-band aperture flux.
Build postage stamps from the checked r-band cutouts supplied by fetch_data.py.
"""
from phot import *
from pathlib import Path
import zipfile,io,warnings
IDS=['target','149771924396930547','149791924594768823','149801923862003683','149761924620012669','149761923791123951']
def snapshot():
    from astropy.io import fits
    from astropy.wcs import WCS,FITSFixedWarning
    warnings.filterwarnings('ignore',category=FITSFixedWarning)
    stars={r['objID']:r for r in rows('ps1_reference.csv')}
    sky=[[192.42621868,34.82472618]]+[[float(stars[i][k]) for k in ['raMean','decMean']] for i in IDS[1:]]
    arrays=[];centers=[];ident=[];header=[]
    for r in rows('weights.csv',RES):
        if r['band']!='r':continue
        with zipfile.ZipFile(DATA/'images_r.zip') as archive:
            raw = archive.read(r['id']+'.fits')
        im,h=fits.getdata(io.BytesIO(raw),header=True)
        xy=WCS(h).all_world2pix(sky,0)
        patches=[];p0=[]
        for (cx,cy) in xy:
            ix,iy=np.rint([cx,cy]).astype(int)
            yy,xx=np.mgrid[iy-16:iy+17,ix-16:ix+17]
            ok=(yy>=0)&(xx>=0)&(xx<im.shape[1])&(yy<im.shape[0])
            piece=np.full((33,33),np.nan,dtype=np.float32)
            piece[ok]=im[yy[ok],xx[ok]]
            patches.append(piece);p0.append([cx-ix,cy-iy])
        arrays.append(patches);centers.append(p0);ident.append(r['id'])
        header.append([h['MAGZP'],h.get('CLRCOEFF',0.),h['SEEING']])
    np.savez_compressed(DATA/'stamps.npz',image=np.array(arrays),center=np.array(centers),id=ident,header=header)
    print('Rebuilt aperture stamps',len(ident),flush=True)
def detectors():
    t0={r['transit']:r for r in rows('transits.csv')}
    with zipfile.ZipFile(DATA/'dr4_coefficients.zip') as z:
        col=np.loadtxt(io.BytesIO(z.read(next(k for k in z.namelist() if k.endswith('AdditionalErrorsGfov.csv')))),delimiter=',',skiprows=1)
    ccd={r['transit_id']:r for r in rows('J1249_ccd.csv')}
    res=[]
    for r in rows('J1249_phot.csv'):
        k=r['transit_id']
        if k not in t0:continue
        p=t0[k]
        flux=float(r['g_flux'])
        assert abs(flux-float(p['g']))<1e-7 and r['source_id']=='1516661563350890752'
        e=np.hypot(float(r['g_flux_error']),np.interp(float(r['g_mag']),col[:,0],col[:,1]))
        assert abs(e-float(p['g_e']))<1e-8
        arr=lambda s:np.fromstring(ccd[k][s].strip('()'),sep=',')
        values,err=arr('af_flux'),arr('af_flux_error')
        good=np.isfinite(values+err)&(err>0)
        assert len(values)==9 and good.sum()>=2
        y=values[good];w=err[good]**-2
        mean=w@y/w.sum()
        change=np.max(abs((w@y-w*y)/(w.sum()-w)-mean))
        factor=U*10**(-.4*(25.7189-19))
        res.append(dict(visit=p['visit'],transit=k,ndet=len(y),flux=flux*factor,corrected_e=e*factor,
          weighted_af=mean*factor,max_abs_deletion=change*factor,
          neff=w.sum()**2/(w@w),chi2_dof=(w@((y-mean)**2))/(len(w)-1)))
    assert len(res)==len(t0)==12
    write('detectors.csv',res)
    print('rise',[(r['ndet'],r['max_abs_deletion']) for r in res if r['visit']=='35'])
def apertures():
    stars={r['objID']:r for r in rows('ps1_reference.csv')}
    mags=np.array([float(stars[i]['rMeanPSFMag']) for i in IDS[1:]])
    colors=np.array([float(stars[i]['gMeanPSFMag']) for i in IDS[1:]])-mags
    weights={r['id']:float(r['weight']) for r in rows('weights.csv',RES) if r['band']=='r'}
    d=np.load(DATA/'stamps.npz')
    a=d['image'].astype(float);c=d['center']
    Y,X=np.mgrid[-16:17,-16:17]
    distance=np.hypot(X-c[:,:,0,None,None],Y-c[:,:,1,None,None])
    sky=np.nanmedian(np.where((distance>9.)&(distance<15.),a,np.nan),axis=(2,3))
    zp,clr,seeing=d['header'].T
    w=np.array([weights[i] for i in d['id']])
    res=[];frame=[]
    for rad in [3.,4.,5.,6.]:
        wt=np.clip(rad+.5-distance,0.,1.)
        cnt=np.sum(np.where(wt>0,wt*(a-sky[:,:,None,None]),0.),axis=(2,3))
        with np.errstate(invalid='ignore'):
            zeros=mags[None,1:]+2.5*np.log10(cnt[:,2:])-clr[:,None]*colors[None,1:]
        g=np.isfinite(zeros)&(abs(zeros-zp[:,None])<.65)
        assert g.sum(axis=1).min()>=2
        zz=np.nanmedian(np.where(g,zeros,np.nan),axis=1)
        # Differential r natural-system flux, with a constant check-object colour correction.
        v=U*cnt[:,0]*10**(-.4*(zz-19.))
        check=U*cnt[:,1]*10**(-.4*(zz+clr*colors[0]-19.))
        assert np.isfinite(v+check).all()
        pos=w.clip(0);neg=-np.minimum(w,0.)
        res.append(dict(radius_pix=rad,peak=pos@v,reference=neg@v,delta=w@v,check_delta=w@check,
                    npeak=int((w>0).sum()),nref=int((w<0).sum()),minimum_calibrators=int(g.sum(axis=1).min())))
        for i,id in enumerate(d['id']):
            frame.append(dict(radius=rad,id=id,weight=w[i],target=v[i],check=check[i],nstar=g[i].sum(),zeropoint=zz[i],seeing=seeing[i]))
    write('apertures.csv',res);write('aperture_frames.csv',frame)
    print('apertures',[(q['radius_pix'],round(q['delta'],3),round(q['check_delta'],3)) for q in res])
if __name__=='__main__':
    snapshot()
    detectors()
    apertures()
