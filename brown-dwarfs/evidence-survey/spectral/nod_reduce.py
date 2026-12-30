"""Re-extract matched A/B nod beams from the raw public H-band CRIRES+
frames of CD−35 2722 B. Beam letters indicate slit positions only.
Preserve their individual shapes and velocities in an independent check.
"""
import os,sys,hashlib,subprocess,io,csv
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.signal import find_peaks
D=Path(__file__).resolve().parent
O=D/'nods'
RAW=Path(os.environ.get('CD_RAW_NODS',O/'raw'));C=299792.458
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return list(csv.DictReader(open(p)))
def save(path,rows):
    with open(path,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def frame(k,display=False):
    path=RAW/k
    assert path.is_file() and k.endswith('.fits') and k.startswith('CRIRE.')
    raw=path.read_bytes()
    if raw[:2]==b'\x1f\x9d':
        raw=subprocess.run(['gzip','-dc'],input=raw,stdout=subprocess.PIPE,check=True).stdout
    with fits.open(io.BytesIO(raw),memmap=False) as f:
        f.verify('exception')
        hdr=f[0].header
        if display:
            print(k,[(q.name,q.shape) for q in f])
            print({x:hdr.get(x) for x in ('ARCFILE','ORIGFILE','OBJECT','EXPTIME','MJD-OBS','ESO SEQ NODPOS','ESO SEQ NODTHROW','ESO INS WLEN ID','ESO INS1 DROT POSANG','ESO DET NDIT','ESO INS SLIT1 WID','ESO SEQ CUMOFFSETX','ESO SEQ CUMOFFSETY')})
        assert hdr['ARCFILE']==k
        img=np.stack([q.data.astype('f4') for q in f[1:4]])
        assert img.shape==(3,2048,2048)
    return hdr,img
def pair(n,show=False):
    r=read(D/'crires_headers.csv')[n]
    paths=r['provenance'].split('|')
    a,x=frame(paths[0],show);b,y=frame(paths[1],show)
    assert a['ESO INS WLEN ID']==b['ESO INS WLEN ID']=='H1567'
    assert {a['ESO SEQ NODPOS'],b['ESO SEQ NODPOS']}=={'A','B'}
    assert 0.<b['MJD-OBS']-a['MJD-OBS']<.05
    sign=1 if a['ESO SEQ NODPOS']=='A' else -1
    return r,(a,b) if sign==1 else (b,a),sign*(x-y)
def inspect(i):
    a,b,d=pair(i,True)
    for h in range(3):
        for k in (192,1024,1856):
            u=np.nanmedian(d[h,:,k-80:k+80],axis=1);u-=np.median(u)
            p=gaussian_filter1d(u,1.3)
            print(h,k,np.percentile(u,[1,50,99]).round(2))
            for m in (1,-1):
                js=find_peaks(p*m,distance=150)[0]
                print('pos' if m==1 else 'neg',[(l,round(p[l],1)) for l in sorted(js[np.argsort(-p[js]*m)[:8]])])
if __name__=='__main__' and sys.argv[1]=='view':
    for p in sorted(RAW.glob('*.fits')):frame(p.name,True)
if __name__=='__main__' and sys.argv[1]=='inspect':
    inspect(int(sys.argv[2]))

POS=np.array([[264,551,820,1072,1310,1534,1747],[251,541,812,1066,1306,1531,1745],[239,532,805,1062,1303,1530,1746]])
THROW=np.array([107,107,106,106,105,105,104])
def robust(x,ax=None):
    return np.nanmedian(abs(x-np.nanmedian(x,axis=ax,keepdims=True)),axis=ax)*1.4826
def trace(img,rough):
    # Fit a free quadratic centre measured in 32 blocks, then estimate the
    # actual spatial light distribution by stacking in that moving system.
    x=np.arange(2048);y=np.arange(rough-34,rough+35)
    s=np.nanmedian(img[y].reshape(len(y),32,64),axis=2).T
    s-=np.nanmedian(s,axis=1)[:,None];a=gaussian_filter1d(np.maximum(0.,s),1.2,axis=1)
    c=y[np.argmax(a,axis=1)]
    t=(x-1023.5)/1024.;b=t.reshape(32,-1).mean(1)
    rms=robust(s,1)
    ok=np.max(a,axis=1)>2.*rms
    if ok.sum()<10:return
    for i in range(6):
        f=np.polyfit(b[ok],c[ok],2)
        pred=np.polyval(f,b)
        q=np.clip(s,0.,None)*np.exp(-.5*((y[None,:]-pred[:,None])/3.)**2)
        c=(q@y)/np.maximum(q.sum(1),.01)
        ok=(np.abs(pred-c)<max(1.0,3.5*robust(pred-c)))&(np.max(a,axis=1)>2.*rms)
        if sum(ok)<10:return
    return np.polyval(f,t),np.std((pred-c)[ok]),int(sum(ok))
def strip(img,rough):
    u=trace(img,rough)
    if u is None:return
    center,scatter,n=u
    x=np.arange(2048)
    r=np.arange(-17,18)
    y=np.rint(center).astype(int)[None,:]+r[:,None]
    if y.min()<0 or y.max()>=2048:return
    val=img[y,x[None,:]].astype(float)
    z=y-center[None,:]
    side=(abs(r)>10)
    bg=np.nanmedian(val[side],axis=0)
    g=val-bg
    # Stellar templates use the raw dispersed pixel coordinate. Only
    # the cross-dispersion profile is interpolated for extraction weights.
    grid=np.arange(-16.,16.01,.25)
    block=x//128
    # Median in each of 16 columns groups on the rest spatial coordinate.
    low=np.floor(grid[:,None]+center[None,:]).astype(int)
    p=low-y[:1];f=grid[:,None]+center[None,:]-low
    vals=g[np.clip(p,0,len(r)-1),x[None,:]]*(1.-f)+g[np.clip(p+1,0,len(r)-1),x[None,:]]*f
    stack=np.nanmedian(vals.reshape(len(grid),16,-1),axis=2)
    avg=np.nanmedian(stack,axis=1);peak=np.max(avg);sigma=robust(avg[abs(grid)>9.])
    if not peak>max(2.,3.*sigma):return
    shape=gaussian_filter1d(stack,1.6,axis=1)
    scale=np.maximum(.1*peak,np.max(shape[abs(grid)<2.5],axis=0))
    ratio=np.maximum(shape/scale[None,:],0.)
    # Interpolate only the spatial profile. Never rebin the flux in x.
    lo=np.clip((z-grid[0])/(grid[1]-grid[0]),0,len(grid)-1.00001)
    i=lo.astype(int);f=lo-i
    Y=((1.-f)*ratio[i,block]+f*ratio[i+1,block])*(abs(z)<=8.)
    Y/=np.maximum(Y.sum(0),.01)
    # Solve each cross section for flux and local sky. Use a clipped
    # empirical background noise with a linearly increasing photon term.
    noise=max(.1,robust(g[side]));mask=np.isfinite(val)&(abs(g)<max(8.*peak,30.*noise))
    vw=np.where(mask,val,0.)
    iv0=1./(noise**2+.7*np.maximum(0.,np.where(mask,g,0.)))
    ok=mask.copy()
    for it in range(4):
        w=ok*iv0
        c=np.sum(w,0);b=np.sum(w*Y,0)
        a=np.sum(w*Y*Y,0);v=np.sum(w*vw,0);m=np.sum(w*vw*Y,0)
        det=np.maximum(a*c-b*b,1.e-18)
        flux=(c*m-b*v)/det;dark=(a*v-b*m)/det
        dif=vw-flux*Y-dark
        if it!=3:ok&=(abs(dif)*np.sqrt(iv0)<6.)
    keep=(np.sum(ok,0)>17)&(np.sum(ok*Y,0)>.45)&(det>1.e-16)
    err=np.sqrt(c/det)
    med=median_filter(flux,size=37,mode='nearest')
    sn=np.median((med/np.maximum(err,.01))[keep])
    # Independent aperture with the same hot-pixel screen.
    core=abs(z)<=4.5
    aper=np.sum(np.where(core&ok,vw-dark,0.),axis=0)
    aper[(core&~ok).any(axis=0)]=np.nan
    if keep.sum()<650 or sn<1.5:return
    flux[~keep]=0.;err[~keep]=0.
    s=np.maximum(avg,0.)*(abs(grid)<8.);s/=s.sum()
    yc=s@grid;wid=np.sqrt(s@(grid-yc)**2);skew=s@(grid-yc)**3/wid**3
    row=dict(start=center[0],center=center[1024],end=center[-1],height=peak,trace_rms=scatter,
             ntrace=n,offset=yc,width=wid,spatial_skew=skew,noise=noise,usable=int(keep.sum()),sn=sn)
    return np.asarray([flux,err,aper],dtype='f4'),row
def xcheck(n,rows,data):
    # Diagnostic only. No IDP velocity, line shape or flux enters the fit.
    z=np.load(D.parent.parent/'companion-data'/'input'/'crires_blocks.npz')
    f=z['flux'][n].astype(float);good=z['mask'][n]==0
    def prep(y,m):
        r=np.nanmedian(y[m])
        u=np.where(m&(y>0.)&(y<2*r),y,r)
        a=u-gaussian_filter1d(u,15.)
        return a/np.linalg.norm(a)
    for a in rows:
        h=a['h'];f0,e,_=data[a['beam'],h]
        u=prep(f0,e>0.);v=prep(f[h],good[h])
        near=np.arange(-25,26)
        q=np.array([u@np.roll(v,i) for i in near])
        a.update(lag=near[q.argmax()],corr=max(q),mirror=max(u@np.roll(v[::-1],i) for i in near))
def reduce(n):
    r,h,d=pair(n);rows=[];raw=[];data=np.zeros((2,21,3,2048),dtype='f4')
    for m,hd in enumerate(h):
        k=hd['ARCFILE']
        raw.append(dict(ix=n,beam=m,name=k,bytes=(RAW/k).stat().st_size,sha=sha(RAW/k),
              mjd=hd['MJD-OBS'],exptime=hd['EXPTIME'],angle=hd['ESO INS1 DROT POSANG'],
              slit=hd['ESO INS SLIT1 WID'],nod=hd['ESO SEQ NODPOS'],throw=hd['ESO SEQ NODTHROW']))
        assert abs(hd['ESO SEQ NODTHROW']-6.)<.05
        for j in range(21):
            det=j%3;o=j//3
            result=strip(d[det] if m==0 else -d[det],POS[det,o]+m*THROW[o])
            if not result:continue
            data[m,j]=result[0]
            rows.append(dict(ix=n,beam=m,h=j,**result[1]))
    assert len(rows)>=16
    xcheck(n,rows,data)
    path=O/('raw_%02d.npz'%n)
    np.savez_compressed(path,raw=data,ix=n)
    for row in raw:
        row.update(extraction_sha=sha(path),size=path.stat().st_size)
    assert np.array_equal(np.load(path)['raw'],data,equal_nan=True)
    save(O/('metadata_%02d.csv'%n),raw);save(O/('trace_%02d.csv'%n),rows)
    print(n,len(rows),np.round([a['corr'] for a in rows],2),[a['lag'] for a in rows],flush=True)
def cleanup(n):
    assert 'CD_RAW_NODS' in os.environ and RAW.name=='cd_raw_nods'
    raw=read(O/('metadata_%02d.csv'%n));r=read(D/'crires_headers.csv')[n]
    path=O/('raw_%02d.npz'%n)
    assert len(raw)==2 and len(read(O/('trace_%02d.csv'%n)))>=16
    assert set(r['provenance'].split('|'))=={a['name'] for a in raw}
    for a in raw:
        p=RAW/a['name'];assert sha(path)==a['extraction_sha'] and p.parent==RAW
        if not p.exists():continue
        assert not p.is_symlink() and sha(p)==a['sha']
        p.unlink()
if __name__=='__main__' and sys.argv[1] in ('reduce','release'):
    for k in map(int,sys.argv[2:]):
        (reduce if sys.argv[1]=='reduce' else cleanup)(k)

def anchor():
    import astropy.units as un
    from astropy.coordinates import SkyCoord,EarthLocation
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download=False;iers.conf.auto_max_age=None
    loc=EarthLocation.from_geodetic(-70.4045*un.deg,-24.6272*un.deg,2635*un.m)
    ref=D.parent.parent/'companion-data'
    # The remote worker uses the pre-extracted SkyCalc grid. Export only
    # the numerical routines (no dependency on FITS reading in that worker).
    code=ref/'atmosphere.py'
    assert sha(code) in (ref/'MANIFEST.sha256').read_text()
    source=code.read_text()
    start=source.index('def parse(band=')
    end=source.index('def model(',start)
    stripped=(source[:start]+source[end:]).replace('from astropy.io import fits\n','')
    (O/'nod_atm.py').write_text('# Numerical functions exported from companion-data/atmosphere.py by nod_reduce.py\n'+stripped)
    z=np.load(ref/'input'/'crires_blocks.npz')
    hdr=read(D/'crires_headers.csv')
    cat={t['dp_id']:t for t in read(ref/'raw'/'es_005_science.csv') if t['instrument']=='CRIRES'}
    assert len(hdr)==23
    vis=[]
    for j,r in enumerate(hdr):
        head=fits.getheader(ref/r['file'])
        for dp in r['provenance'].split('|'):
            t=cat[dp[:-5]]
            assert t['release_date'][:10]<='2026-12-26'
            vis.append(dict(ix=j,dp=dp,ra=head['RA'],dec=head['DEC'],mjd=float(t['mjd_obs']),
                   dit=float(t['exposure']),airmass=float(r['airmass']),release=t['release_date'],
                   program=t['prog_id'],access='https://dataportal.eso.org/dataPortal/file/'+dp[:-5]))
    pos=SkyCoord([k['ra'] for k in vis]*un.deg,[k['dec'] for k in vis]*un.deg)
    t=Time([k['mjd']+k['dit']/172800. for k in vis],format='mjd',scale='utc',location=loc)
    history=iers.IERS_A.open(str(O/'finals2000A.all'))
    with iers.earth_orientation_table.set(history):
        b=pos.radial_velocity_correction(obstime=t).to_value('km/s')
        time=(t.tdb+t.light_travel_time(pos)).jd
        assert np.all(history.ut1_utc(t,return_status=True)[1]>=0)
        assert np.all(history.pm_xy(t,return_status=True)[-1]>=0)
    for k,u,v in zip(vis,b,time):
        k.update(berv=u,bjd=v);assert abs(u-float(hdr[k['ix']]['bary_kms']))<.06
    save(O/'frames.csv',vis)
    # Quadratic-plus residuals in the archive wavelength solutions can
    # reach important levels here. Save every approximate wavelength in
    # linear velocity units rather than rounding first to float32 nm.
    src=z['wave'];mid=src[1,:,1024]
    logx=C*np.log(src/mid[None,:,None])
    assert logx.shape==(23,21,2048) and (np.diff(logx,axis=-1)>0.).all()
    info=logx.astype('f4')
    assert np.max(abs(logx-info))<.0001
    # Delta code to 0.1 m/s (<0.05 m/s rounding), same physical content.
    x=np.rint(logx*1.e4).astype('i4')
    code=np.diff(x,axis=-1)
    assert np.max(abs(code))<32700
    p=O/'wave.npz'
    np.savez_compressed(p,x0=x[:,:,0],dx=code.astype('i2'),ref=mid)
    with np.load(p) as a:
        y=np.cumsum(np.concatenate([a['x0'][:,:,None],a['dx']],axis=-1),axis=-1)*1.e-4
        assert np.max(abs(logx-y))<.000051
    print(len(vis),p.stat().st_size,np.max(abs(logx-y)),flush=True)
if __name__=='__main__' and sys.argv[1]=='anchor':anchor()
