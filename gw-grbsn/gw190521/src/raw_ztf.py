"""Replay of the parent project fixed-coordinate ZTF PSF reduction.
Default input is the 63 original r-band images. With --cutouts, check
all 615 archive requests against the provenance file and refit every
available image. The reduction and its thresholds are kept unchanged.
"""
from pathlib import Path
import argparse, warnings
from functools import lru_cache
import numpy as np
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
import io,hashlib,zipfile
from phot import DATA,ROOT,RES,rows,write
RA,DEC=192.42621868,34.82472618
GWGPS=1242442967.4
def mad(a,axis=None):
    a=np.asarray(a)
    return 1.4826022*np.nanmedian(np.abs(a-np.nanmedian(a,axis=axis,keepdims=True)),axis=axis)

def num(v,default=np.nan):
    return float(v) if v not in ('',None,'null') else default

def fl(m):return 10**(-.4*(np.asarray(m)-19))
def mag(f):return 19-2.5*np.log10(np.asarray(f))

def dates(mjd_utc,site='palomar',expo=0):
    """Ground MJD (UTC) to BJD (TDB) minus the vacuum geocentric trigger at SSB."""
    from astropy import units as u
    from astropy.time import Time
    from astropy.coordinates import SkyCoord,EarthLocation
    from astropy.utils import iers
    iers.conf.auto_download=False
    iers.conf.auto_max_age=None
    loc=EarthLocation.from_geodetic(-116.8598*u.deg,33.3573*u.deg,1706*u.m) if site=='palomar' else EarthLocation.from_geocentric(0,0,0,unit='m')
    xyz=SkyCoord(RA*u.deg,DEC*u.deg)
    t=Time(np.asarray(mjd_utc)+.5*np.asarray(expo)/86400,format='mjd',scale='utc',location=loc)
    return (t.tdb+t.light_travel_time(xyz)).mjd-ssb0()

def ssb0():
    from astropy import units as u
    from astropy.time import Time
    from astropy.coordinates import SkyCoord,EarthLocation
    from astropy.utils import iers
    iers.conf.auto_download=False
    iers.conf.auto_max_age=None
    t=Time(GWGPS,format='gps',location=EarthLocation.from_geocentric(0,0,0,unit='m'))
    return (t.tdb+t.light_travel_time(SkyCoord(RA*u.deg,DEC*u.deg))).mjd



# Central calibrators have PS1 r between 13.7 and 16.5. Check object is kept blind
# to PSF construction, zero point, and frame-quality decisions. All positions are fixed
# using PS1 except the target astrometric centroid from Gaia.
CAL=('149791924594768823','149801923862003683','149761924620012669','149761923791123951')
CHECK='149771924396930547'
STARS={r['objID']:r for r in rows('ps1_reference.csv')}
POS=[(RA,DEC)]+[(float(STARS[s]['raMean']),float(STARS[s]['decMean'])) for s in (CHECK,)+CAL]
YY,XX=np.mgrid[-7:8,-7:8]
XY=np.column_stack([XX.ravel(),YY.ravel()])
R2=XX**2+YY**2
MASK=R2<=49
MAT=np.column_stack([np.ones(MASK.sum()),XX[MASK]/7,YY[MASK]/7])
IDX=np.array([[a,b] for a in (-75,-56,-37,-19,0,19,37,56,75) for b in (-71,-51,-31,-12,9,28,49,70) if abs(a)+abs(b)>23])

def pos(x,y):
    i,j=int(np.floor(x+.5)),int(np.floor(y+.5))
    return i,j,x-i,y-j

def slice15(im,i,j):
    if i<7 or j<7 or i+7>=im.shape[1] or j+7>=im.shape[0]:
        raise ValueError('off_cutout')
    return im[j-7:j+8,i-7:i+8]

def moffat(x,y,fwhm,q,rho,beta):
    # Effective PSF sampled at pixel centres. Calibrate its amplitude on the same frame.
    sig=fwhm/(2*np.sqrt(2**(1/beta)-1))
    ax,ay=sig*np.exp(q),sig*np.exp(-q)
    rad=((x/ax)**2+(y/ay)**2-2*rho*x*y/(ax*ay))/(1-rho**2)
    return (beta-1)/(np.pi*ax*ay*np.sqrt(1-rho**2))*(1+rad)**(-beta)

def fitstar(im,x,y,seeing,noise,gain,sat):
    i,j,c,d=pos(x,y)
    stamp=slice15(im,i,j)
    a=stamp[MASK]
    if not np.isfinite(a).all() or max(a)>sat*.84:raise ValueError('star_mask')
    b=np.median(stamp[R2>24])
    f=np.sum((stamp-b)[R2<25])
    if f<=50*noise:raise ValueError('star_snr')
    # Fit background, amplitude, two location corrections and four PSF parameters.
    s=np.sqrt(noise**2+np.maximum(a-b,0)/gain)
    def fun(z):
        dc,dd,t,sky,fwhm,q,rho,beta=z
        P=moffat(MAT[:,1]*7-c-dc,MAT[:,2]*7-d-dd,fwhm,q,rho,beta)
        return (a-(b+sky*noise+t*f*P))/s
    start=[0,0,1,0,np.clip(seeing,1.3,5.5),0,0,3]
    r=least_squares(fun,start,bounds=([-1,-1,.45,-4,1.05,-.35,-.6,1.5],
                                       [1,1,2.8,4,6,.35,.6,10]),loss='soft_l1',f_scale=2.5,max_nfev=55)
    if not r.success or np.max(abs(r.x[:2]))>.8 or np.median(abs(r.fun))>2:raise ValueError('bad_star')
    return r.x

def extract(stamp,c,d,shape,noise,gain):
    if not np.isfinite(stamp[MASK]).all():raise ValueError('bad_pixel')
    P=moffat(XX-c,YY-d,*shape)
    X=np.column_stack([P[MASK],MAT])
    z=stamp[MASK]
    b=np.median(stamp[(R2>25)&MASK])
    w=1/(noise**2+np.maximum(z-b,0)/gain)
    iv=np.linalg.inv(X.T@(X*w[:,None]))
    B=iv@(X.T*w)
    est=B@z
    chi=np.sum(w*(z-X@est)**2)/(len(z)-4)
    # Fixed-radius sky-subtracted aperture, independently calibrated below.
    rr=(XX-c)**2+(YY-d)**2
    ap=np.clip(4.5-np.sqrt(rr),0,1)
    bg=stamp[(rr>=5**2)&(rr<=7**2)]
    aperture=np.sum((stamp-np.median(bg))*ap)
    return est[0],np.sqrt(iv[0,0]),chi,aperture

def blank_scale(im,i,j,c,d,shape,noise):
    # Avoid the target in blank positions. Treat source confusion as part of the
    # measured repeatability. A small fraction of stars are suppressed by MAD.
    P=moffat(XX-c,YY-d,*shape)[MASK]
    X=np.column_stack([P,MAT])
    A=np.linalg.solve(X.T@X,X.T)[0]
    px=IDX[:,0,None]+i+XX[MASK]
    py=IDX[:,1,None]+j+YY[MASK]
    valid=(px.min(axis=1)>=0)&(py.min(axis=1)>=0)&(px.max(axis=1)<im.shape[1])&(py.max(axis=1)<im.shape[0])
    a=im[py[valid],px[valid]]@A
    a=a[np.isfinite(a)]
    if len(a)<18:raise ValueError('blank_count')
    return np.median(a),mad(a),noise*np.linalg.norm(A),len(a)

def one(row,read_image):
    name=row['filefracday']
    k=row['filtercode'][-1]
    out=dict(id=name,expid=row['expid'],field=row['field'],ccd=row['ccdid'],qid=row['qid'],band=k,
             mjd=float(row['obsjd'])-2400000.5,exptime=float(row['exptime']),
             infobits=int(row['infobits']),seeing=num(row['seeing']),depth=num(row['maglimit']),
             airmass=num(row['airmass']),use=0,quality='pending')
    image=read_image(name)
    if image is None:return dict(out,quality='missing_file')
    # A FITS request may still be streaming during a provisional reduction.
    size=len(image)
    if size%2880 or size<2880:return dict(out,quality='incomplete_file')
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            im,h=fits.getdata(io.BytesIO(image),header=True)
            im=im.astype(float)
            w=WCS(h)
            xy=w.all_world2pix(POS,0)
        if abs(h['OBSJD']-float(row['obsjd']))>2e-5:raise ValueError('wrong_epoch')
        if int(h['FIELDID'])!=int(row['field']) or int(h['QID'])!=int(row['qid']):raise ValueError('wrong_field')
        noise=mad(im[::2,::2])
        gain=float(h['GAIN'])
        zp=float(h['MAGZP'])
        if not np.isfinite(zp) or not 21<zp<30 or not 0<noise<1000:raise ValueError('image_scale')
        out.update(header_zp=zp,zprms=h.get('MAGZPRMS'),clr=h.get('CLRCOEFF',0),noise=noise)
        good=[]
        for sid,(x,y) in zip(CAL,xy[2:]):
            try:
                c=fitstar(im,x,y,out['seeing'],noise,gain,h.get('SATURATE',48000))
                good.append((sid,x,y,c))
            except (ValueError,np.linalg.LinAlgError,FloatingPointError):
                continue
        out['nstar']=len(good)
        if len(good)<2:raise ValueError('few_stars')
        coeff=np.vstack([g[-1] for g in good])
        shape=np.median(coeff[:,4:],axis=0)
        shift=np.median(coeff[:,:2],axis=0)
        out.update(fwhm=shape[0],axis=shape[1],rho=shape[2],beta=shape[3],dx=shift[0],dy=shift[1])
        # Apply the median centroid correction on all fixed coordinates.
        Z,A=[],[]
        clr=float(h.get('CLRCOEFF',0))
        for sid,x,y,_ in good:
            si=STARS[sid]
            i,j,c,d=pos(x+shift[0],y+shift[1])
            f,e,chi,ap=extract(slice15(im,i,j),c,d,shape,noise,gain)
            if min(f,ap)<=0:continue
            col=float(si['gMeanPSFMag'])-float(si['rMeanPSFMag']) if k!='i' else float(si['rMeanPSFMag'])-float(si['iMeanPSFMag'])
            # PS1 magnitude = instrumental magnitude + ZP + clr * PS1 colour.
            instr=float(si[k+'MeanPSFMag'])-clr*col
            Z.append(instr+2.5*np.log10(f))
            A.append(instr+2.5*np.log10(ap))
        if len(Z)<2:raise ValueError('calibrators')
        cal=np.median(Z)
        apcal=np.median(A)
        zsig=max(.006,mad(Z)/np.sqrt(len(Z)))
        out.update(zp=cal,ap_zp=apcal,zscatter=mad(Z),zp_err=zsig)
        for obj,(x,y) in zip(('target','check'),xy[:2]):
            i,j,c,d=pos(x+shift[0],y+shift[1])
            try:
                stamp=slice15(im,i,j)
                f,e,chi,ap=extract(stamp,c,d,shape,noise,gain)
                if obj=='target':
                    off,sc,sc0,nblank=blank_scale(im,i,j,c,d,shape,noise)
                    out.update(blank_offset=off,blank_scatter=sc,blank_expected=sc0,nblank=nblank)
                std=np.sqrt(max(0,e**2-sc0**2)+max(sc,sc0)**2)
                factor=fl(cal)
                flux=f*factor
                err=np.hypot(std*factor,flux*.921034*zsig)
                out.update({obj+'_flux':flux,obj+'_err':err,obj+'_ap':ap*fl(apcal),
                            obj+'_chi':chi,obj+'_snr':flux/err})
                if obj=='target':
                    out.update(raw_counts=f,raw_err=e,lim5=mag(5*sc*factor) if sc>0 else np.nan)
            except (ValueError,np.linalg.LinAlgError):
                if obj=='target':raise
        # Pre-specified cuts on image diagnostics, never on target significance.
        if out['infobits']>=33554432:raise ValueError('infobits')
        if not 1<out['seeing']<4:raise ValueError('seeing')
        if abs(cal-zp)>.22 or mad(Z)>.13:raise ValueError('zp_outlier')
        if not np.isfinite(out['target_err']) or out['target_err']<=0:raise ValueError('invalid_error')
        out.update(use=1,quality='ok')
    except TypeError as e:
        if 'buffer is too small' not in str(e):raise
        out.update(quality='incomplete_file')
    except (ValueError,OSError,KeyError,IndexError,RuntimeError,np.linalg.LinAlgError) as e:
        out.update(quality=str(e)[:80])
    return out

def replay(cutouts=None,paired=False,save=True):
    catalog={v['filefracday']:v for v in rows('ztf_frames.csv')}
    record={v['id']:v for v in rows('reduction_forced.csv')}
    ledger={Path(v['file']).stem:v for v in rows('origins.csv',RES)
            if v['file'].startswith('data/ztf/cutouts/')}
    assert set(catalog)==set(record)==set(ledger) and len(catalog)==615
    selected={k for k,v in ledger.items() if cutouts is not None or v['contrast']=='1'}
    dw={v['id']:float(v['weight']) for v in rows('weights.csv',RES) if v['band']=='r'}
    assert set(dw)<=selected and len(dw)==63
    if paired:
        assert cutouts is None
        dw={v['g_id']:float(v['weight']) for v in rows('color_pairs.csv',RES) if v['dataset']=='base'}
        selected=set(dw)
        assert len(dw)==24
    out=[]
    with zipfile.ZipFile(DATA/('images_g.zip' if paired else 'images_r.zip')) as archive:
        def read_image(name):
            item=ledger[name]
            if item['status']=='HTTP_404':return None
            file=name+'.fits'
            image=(cutouts/file).read_bytes() if cutouts else archive.read(file)
            assert hashlib.sha256(image).hexdigest()==item['sha256'],name
            return image
        for key in sorted(selected):
            v=one(catalog[key],read_image)
            assert v['quality']==record[key]['quality'],(key,v['quality'],record[key]['quality'])
            if v['use']:
                assert v['nstar']==int(record[key]['nstar'])
            out.append(v)
            if len(out)%100==0:print(len(out),'of',len(selected),'frames',flush=True)
    t=dates([r['mjd'] for r in out],expo=[r['exptime'] for r in out])
    factor=3631.*1.e6*10**(-.4*19.)
    raw=[]
    for v,day in zip(out,t):
        ref=record[v['id']]
        if not v['use']:continue
        raw.append(dict(id=v['id'],band=v['band'],day=day,flux=v['target_flux']*factor,
           se=v['target_err']*factor,comparison=v['check_flux']*factor,n=v['nstar'],
           d_flux=(v['target_flux']-float(ref['target_flux']))*factor,
           d_error=(v['target_err']-float(ref['target_err']))*factor,
           d_t_s=(day-float(ref['t']))*86400.,w=dw.get(v['id'],0.)))
    assert len(raw)==(491 if cutouts else len(dw))
    d=np.max(np.abs([[v[k] for k in ('d_flux','d_error','d_t_s')] for v in raw]),axis=0)
    print('maximum differences in microJy, microJy, seconds',d,flush=True)
    # Allow small differences across numerical libraries and IERS table versions.
    assert d[0]<.02 and d[1]<.01 and d[2]<.1,d
    filename='raw_all.csv' if cutouts else ('raw_paired_g.csv' if paired else 'raw_contrast.csv')
    if save:write(filename,raw)
    print('contrast from refit',sum(v['w']*v['flux'] for v in raw),
          'check star',sum(v['w']*v['comparison'] for v in raw))
    return raw
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--cutouts',type=Path)
    replay(parser.parse_args().cutouts)
