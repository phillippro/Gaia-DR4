"""Reduce separate HST observations of SCR 0838, FU Tau and Delorme 1.
Coordinates for locating a cutout are never used as a fitted position.
"""
from imaging import *
from scipy.ndimage import gaussian_filter,median_filter
import hashlib,os,gzip
W=P/'wfc';subsets={'icp':'scr83','icy':'delorme','iec':'futau'}
def key(p):return subsets[p.name[:3]]
def sha(f):
    h=hashlib.sha256()
    with open(f,'rb') as s:
        for b in iter(lambda:s.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def stamp(p):
    q=W/(p.name+'.gz')
    if q.is_file():
        with fits.open(q) as f:assert sha(p)==f[0].header['ORIGSHA']
        return q
    assert key(p)=='scr83'
    with fits.open(p,memmap=False) as f:
        for h in f:
            if 'CHECKSUM' in h.header:assert h.verify_checksum()==1
        w=WCS(f['SCI',2].header,f);ref=apparent('scr83',f[0].header['EXPSTART'])
        a,b=w.all_world2pix([ref],0)[0]
        i,j=int(a)-50,int(b)-50
        assert 100<i<3900 and 50<j<1900
        z=w.to_fits(relax=True);g=z[0].header
        for a in ('EXPSTART','EXPEND','EXPTIME','FILTER','ROOTNAME','CAL_VER','PCTECORR','PROPOSID','APERTURE'):
            if a in f[0].header:g[a]=f[0].header[a]
        g['ORIGSHA']=sha(p);g['ORIGX']=i;g['ORIGY']=j
        for h in f[1:]:
            if h.name in ('SCI','DQ','ERR'):
                if h.header['EXTVER']!=2:continue
                z.append(fits.ImageHDU(data=h.data[j:j+101,i:i+101].copy(),name=h.name))
        tmp=p.parent/(p.name+'.tmp.gz')
        z.writeto(tmp,overwrite=True,checksum=True)
        with fits.open(tmp) as out:
            check=WCS(out[0].header,out)
            y,x=np.mgrid[j:j+101:8,i:i+101:8];xy=np.c_[x.ravel(),y.ravel()]
            np.testing.assert_allclose(check.all_pix2world(xy,0),w.all_pix2world(xy,0),atol=1.e-12,rtol=0)
            for n in ('SCI','ERR','DQ'):np.testing.assert_array_equal(out[n].data,f[n,2].data[j:j+101,i:i+101])
            assert all(a.verify_checksum()==1 for a in out)
        tmp.replace(q)
    return q
def load(p):
    with fits.open(p) as f:
        k=key(p);h=f[0].header;w=WCS(h if 'ORIGX' in h else f['SCI'].header,f)
        assert h['ROOTNAME'].lower()==p.name.split('_')[0]
        t=(h['EXPSTART']+h['EXPEND'])*.5
        band=h['FILTER'];sh=h.get('ORIGSHA') or sha(p)
        off=np.array([h.get('ORIGX',0),h.get('ORIGY',0)])
        x=f['SCI'].data.astype(float);e=f['ERR'].data.astype(float)
        dq=f['DQ'].data.astype(int)&65535
    name=p.name.split('.fits')[0]+'.fits'
    hdr=dict(key=k,frame=name,band=band,mjd=t,seconds=h['EXPTIME'],sha256=sh,url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/'+name)
    return k,hdr,x,e,dq,w,off
def one(p):
    k,hdr,x,err,dq,w,off=load(p)
    ir=k=='delorme';guess=w.all_world2pix([apparent(k,hdr['mjd'])],0)[0]-off
    # Locate each peak in a broad region around a catalog projection.
    # The FLC displacement in FU Tau is shared at the few-pixel level.
    y,u=np.indices(x.shape)
    filt=gaussian_filter(median_filter(x,3),.55)
    def peak(C,radius):
        use=(np.hypot(u-C[0],y-C[1])<radius)&np.isfinite(filt)
        if ir:use&=(dq==0)
        j,i=np.unravel_index(np.argmax(np.where(use,filt,-np.inf)),x.shape)
        assert use[j,i]
        return np.array([i,j])
    A=peak(guess,10. if k=='futau' else 4.5)
    if k=='scr83':
        # Look for the second bright peak in an annulus around the primary.
        radial=np.hypot(u-A[0],y-A[1])
        j,i=np.unravel_index(np.argmax(np.where((radial>6.)&(radial<16.),filt,-np.inf)),x.shape)
        B=np.array([i,j])
    else:
        ids=next(r for r in csv.DictReader(open(P/'targets.csv')) if r['key']==k)
        g=next(r for r in csv.DictReader(open(P/'data'/'gaia.csv')) if r['source_id']==ids['b_id'])
        year=(hdr['mjd']+2400000.5-JD)/365.25
        lat=float(g['dec'])
        guessB=w.all_world2pix([[float(g['ra'])+year*float(g['pmra'])/np.cos(np.deg2rad(lat))/3.6e6,
                                     lat+year*float(g['pmdec'])/3.6e6]],0)[0]-off
        B=peak(guessB+A-guess,3. if ir else 4.2)
    seed=np.array([A,B],float)
    # Test the DQ mask separately from the short-exposure primary fit.
    dq0=[int(dq[j,i]) for i,j in (A,B)]
    clean=max(dq0)==0 and (ir or max(x[j,i] for i,j in (A,B))<55000.)
    hdr.update(dqA=dq0[0],dqB=dq0[1],peakA=x[A[1],A[0]],peakB=x[B[1],B[0]],clean=int(clean))
    rows=[]
    bad=((dq & ~4096)!=0)|~np.isfinite(x+err)
    for mode in ['moffat','moffat_wide','gauss','gauss_uniform','centroid']:
        # In the IR binary, the bright AB photocentre can be resolved
        # only partially. Its position and contrast are diagnostic only.
        try:
            pix,flux,width,score=centers(x,err,bad,seed,hdr['band'],mode)
        except AssertionError:
            if not ir and clean:raise
            continue
        pix+=off;v=orient(w,pix)
        rows.append(dict(**hdr,model=mode,east=v[0],north=v[1],sep=np.linalg.norm(v),pa=np.degrees(np.arctan2(*v))%360,
            ax=pix[0,0],ay=pix[0,1],bx=pix[1,0],by=pix[1,1],ratio=flux[1]/flux[0],width=width,score=score))
    print(p.name,hdr['band'],A,B,dq0,clean,len(rows),*[np.round([t['sep'],t['pa']],2) for t in rows[:1]],flush=True)
    return hdr,rows
def main():
    history=[];rows=[];visits=[]
    for f in sorted(W.glob('*fits')):
        if key(f)=='scr83':
            q=stamp(f)
            if '--release' in sys.argv:
                # Only the five downloads made for this analysis. Stamps have
                # already passed checksums, astrometry and pixel comparisons.
                assert f.parent==W and f.name in ['icp503'+n+'q_flc.fits' for n in ('gd','ge','g7','gb','gh')]
                assert not f.is_symlink() and q.is_file()
                with fits.open(q) as r:assert sha(f)==r[0].header['ORIGSHA'] and all(a.verify_checksum()==1 for a in r)
                f.unlink()
            continue
        h,r=one(f);history.append(h);rows.extend(r)
    for f in sorted(W.glob('icp*.fits.gz')):
        h,r=one(f);history.append(h);rows.extend(r)
    for k in sorted(set(r['key'] for r in rows)):
        a=[r for r in rows if r['key']==k and r['clean']];assert a
        p=np.array([[r['east'],r['north']] for r in a])
        z=np.median(p,axis=0);s=np.linalg.norm(z);b=np.degrees(np.arctan2(*z))%360
        core={'delorme':25.,'scr83':2.,'futau':4.}[k];floor=np.hypot(core,max(np.std(p,axis=0)))
        cam='WFC3IR' if k=='delorme' else 'UVIS'
        visits.append(dict(key=k,cam=cam,mjd=np.mean([r['mjd'] for r in a]),east=z[0],north=z[1],sep=s,pa=b,
            sigma_r=np.hypot(floor,s*.0015),sigma_t=np.hypot(floor,s*.0018),n=len(set(r['frame'] for r in a)),
            use='hold' if k=='delorme' else 'core'))
    save(P/'wfc_positions.csv',rows);save(P/'wfc_visits.csv',visits);save(P/'wfc_files.csv',history)
if __name__=='__main__':main()
