"""Fit a raw IRDIS plate without seeding its orientation, parity or star matches."""
import csv
import io
import subprocess
import hashlib
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1] / 'work' / 'sphere'
FIELD = 'SPHER.2015-11-29T02:32:41.178'


def get_field():
    with (ROOT/'inventory.csv').open() as stream:
        rec, = [entry for entry in csv.DictReader(stream) if entry['dp_id']==FIELD]
    raw=ROOT/'raw'/(FIELD+'.raw')
    assert hashlib.sha256(raw.read_bytes()).hexdigest()==rec['source_sha256']
    with raw.open('rb') as stream:
        data=subprocess.run(['gzip','-dc'],stdin=stream,capture_output=True,check=True).stdout
    with fits.open(io.BytesIO(data),memmap=False) as hdul:
        h=hdul[0].header
        assert (h['ESO INS4 COMB ROT'],h['ESO INS1 OPTI1 NAME'],h['ESO INS1 OPTI2 NAME'])==(
            'PUPIL','ST_ALC2','D_H23')
        assert h['ARCFILE']==FIELD+'.fits'
        image=np.median(hdul[0].data[:,:,:1024],axis=0).astype(float)
    angle=(h['ESO TEL PARANG START']+h['ESO TEL PARANG END'])/2.
    sync=(h['ESO TEL ALT']-2*h['ESO INS4 DROT2 BEGIN']+90.)%180.-90.
    assert abs(sync)<.01
    return image,2000+(h['MJD-OBS']-51544.5)/365.25,angle,sync


def peaks(image):
    # Smooth a median-cleaned detector image to detect stars. Refine by
    # iterated weighted centroids in 13 by 13 pixel stamps.
    cleaned=ndi.median_filter(image,size=3)
    signal=ndi.gaussian_filter(cleaned,1.5)-ndi.gaussian_filter(cleaned,7)
    sky=signal[55:-55,55:-55]
    noise=1.483*np.median(abs(sky-np.median(sky)))
    mask=(signal==ndi.maximum_filter(signal,size=11))&(signal>5*noise)
    mask[:48]=mask[-48:]=False
    mask[:,:48]=mask[:,-48:]=False
    yy,xx=np.where(mask)
    y,x=np.mgrid[-6:7,-6:7]
    results=[]
    for i in np.argsort(-signal[yy,xx])[:100]:
        u,v=xx[i],yy[i]
        stamp=cleaned[y+v,x+u]
        val=stamp-np.median(stamp[x*x+y*y>=25.])
        if np.max(val)<=0:continue
        scale=1.48*np.median(np.abs(val[x*x+y*y>=25.]))
        if val[6,6]<5*scale:continue
        dx=dy=0.
        for _ in range(12):
            z=val.clip(0.)*np.exp(-((x-dx)**2+(y-dy)**2)/8.)
            dx,dy=np.sum(z*x)/np.sum(z),np.sum(z*y)/np.sum(z)
        if np.hypot(dx,dy)>2:continue
        results.append([u+dx,v+dy])
    return np.asarray(results)


def gnomonic(epoch):
    with (ROOT/'cal/field_bright.csv').open() as stream:
        rows=[row for row in csv.DictReader(stream)
              if row['pmra'] and row['pmdec'] and row['ra_error'] and row['dec_error']
              and np.hypot(float(row['ra_error']),float(row['dec_error']))<10]
    rows.sort(key=lambda r:float(r['phot_g_mean_mag']))
    def column(k):return np.array([float(r[k]) for r in rows])
    # Propagate in the two local tangent directions before projection.
    ra,dec=np.radians(column('ra')),np.radians(column('dec'))
    ra0,dec0=np.radians([5.99,-72.091])
    dt=epoch-column('ref_epoch')
    ra+=np.radians(dt*column('pmra')/3.6e6)/np.cos(dec)
    dec+=np.radians(dt*column('pmdec')/3.6e6)
    a,b=np.cos(dec)*np.cos(ra-ra0),np.sin(dec)
    top=np.column_stack([np.cos(dec)*np.sin(ra-ra0),b*np.cos(dec0)-a*np.sin(dec0)])
    sky=np.degrees(top/(a*np.cos(dec0)+b*np.sin(dec0))[:,None])*3600000.
    return sky,np.array([r['source_id'] for r in rows])


def blind(x,sky):
    """Enumerate wide bright pairs at both parities, across all position angles."""
    db=cKDTree(sky)
    def complex2(a):return a[:,0]+1j*a[:,1]
    src=complex2(x)
    picks=complex2(sky[:80])
    d=picks[:,None]-picks[None,:]
    i,j=np.triu_indices(min(len(src),16),1)
    trials=[]
    for a,b in zip(i,j):
        if abs(src[a]-src[b])<330:continue
        scale=abs(d)/abs(src[a]-src[b])
        u,v=np.where((scale>11.9)&(scale<12.6))
        if len(u)==0:continue
        for parity,z in ((1,src),(-1,src.conjugate())):
            factor=d[u,v]/(z[a]-z[b])
            locations=picks[u,None]+factor[:,None]*(z-z[a])[None,:]
            points=np.stack([locations.real,locations.imag],axis=-1)
            dist,_=db.query(points,distance_upper_bound=70.)
            score=np.sum(np.maximum(0.,1-(dist/70.)**2),axis=1)
            k=np.argmax(score)
            trials.append((float(score[k]),parity,points[k]))
    scores={p:max(s for s,r,_ in trials if p==r) for p in (1,-1)}
    _,parity,positions=max(trials,key=lambda item:item[0])
    # The winning parity follows from the number and precision of the matches.
    for cutoff in (75,50,35,25,20,20):
        dist,index=db.query(positions)
        keep=np.flatnonzero(dist<cutoff)
        assert len(keep)>8 and len(np.unique(index[keep]))==len(keep)
        design=np.column_stack([x,np.ones(len(x))])
        coef=np.linalg.lstsq(design[keep],sky[index[keep]],rcond=None)[0]
        positions=design@coef
    return keep,index[keep],parity,scores


def calibrate():
    im,epoch,par,sync=get_field()
    x=peaks(im)
    sky,ids=gnomonic(epoch)
    i,j,parity,scores=blind(x,sky)
    design=np.column_stack([x[i]-x[i].mean(axis=0),np.ones(len(i))])
    coef=np.linalg.lstsq(design,sky[j],rcond=None)[0]
    plate=coef[:2].T
    err=np.linalg.norm(design@coef-sky[j],axis=1)
    assert np.sign(np.linalg.det(plate))==parity
    assert len(err)>=15 and np.max(err)<25. and np.min(np.linalg.norm(plate,axis=0))>11.9
    loo=[]
    for k in range(len(err)):
        keep=np.arange(len(err))!=k
        alt=np.linalg.lstsq(design[keep],sky[j[keep]],rcond=None)[0][:2].T
        loo.append(alt)
    meta=dict(file=FIELD,n=len(err),detected=len(x),catalog=len(sky),parity=parity,
              score_preserve=scores[1],score_reflect=scores[-1],source_ids=ids[j].tolist(),
              detector_xy=x[i].tolist(),catalog_en_mas=sky[j].tolist(),residual_mas=err.tolist(),
              raw_xy_to_en=plate.tolist(),ref_parang=par,sync_deg=sync,
              rms_mas=float(np.sqrt(np.mean(err**2))),max_mas=float(np.max(err)),
              mas_per_pixel=np.linalg.norm(plate,axis=0).tolist())
    return plate,par,meta,np.asarray(loo)


if __name__=='__main__':
    m,_,summary,_=calibrate()
    print(m)
    print({k:v for k,v in summary.items() if not isinstance(v,list)})
