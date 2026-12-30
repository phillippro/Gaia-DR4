"""Read ESO Phase 3 CRIRES+ products, with a fixed association to the A and standard frames.
No spectrum is used more than once. Each Phase 3 product combines a nod pair.
"""
import csv,sys,os,hashlib,re,subprocess,datetime
from pathlib import Path
import numpy as np

D=Path(__file__).resolve().parent
F=Path(os.environ.get('GL_SPECTRA',D/'archive'))
C=299792.458
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def write(name,rows):
    with (D/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def get():
    a=[r for r in read(D.parent/'gravity'/'gl229_obscore.csv') if r['target_name'] in ['HD 42581 B','HD 42581'] and 60359.<float(r['t_min'])<60589.]
    b=[r for r in read(D.parent/'gravity'/'gl229_controls.csv') if r['target_name']=='10 Lep']
    assert len(a)==30 and len(b)==9
    return a+b
def curve(t,period=12.1346,e=.2317,inc=31.8,w=2.3,phase=.0716,mtot=71.):
    """Use the inner relative orbit to label components. No new outer position or RV."""
    M=2*np.pi*((np.asarray(t)-60304.17635003472)/period-phase)
    E=M.copy()
    for i in range(10):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    th=2.*np.arctan2(np.sqrt(1+e)*np.sin(E*.5),np.sqrt(1-e)*np.cos(E*.5))
    a=(mtot/1047.35*(period/365.25)**2)**(1./3.)
    K=2*np.pi*a*149597870.7*np.sin(np.deg2rad(inc))/(period*86400*np.sqrt(1-e*e))
    return K*(np.cos(th+np.deg2rad(w))+e*np.cos(np.deg2rad(w)))
def build(fetch=False):
    from astropy.io import fits
    from astropy.time import Time
    from astropy.coordinates import SkyCoord,EarthLocation
    from astropy.utils import iers
    from astropy import units as u
    iers.conf.auto_download=False
    iers.conf.auto_max_age=None
    F.mkdir(parents=True,exist_ok=True)
    epochs=read(D.parent/'inputs/gl229_double.csv')
    days=np.r_[[float(a['mjd']) for a in epochs],60584.38254,60587.34674]
    reg=read(D/'index.csv') if (D/'index.csv').exists() else []
    infos=[];arr={k:[] for k in ['WAVE','FLUX','ERR','QUAL','ORDER','DETEC','XPOS']};seen=set()
    loc=EarthLocation.from_geodetic(-70.40459,-24.62722,2635.)
    for i,r in enumerate(get()):
        aid=r['access_url'].rsplit('?',1)[-1];assert re.fullmatch(r'ADP[.0-9:T-]+',aid)
        t=(float(r['t_min'])+float(r['t_max']))*.5
        k=int(np.argmin(abs(t-days)));assert abs(t-days[k])<.08
        role={'HD 42581':'A','HD 42581 B':'B','10 Lep':'tell'}[r['target_name']]
        p=F/(str(i)+'.fits')
        url='https://dataportal.eso.org/dataPortal/file/'+aid
        if fetch and not p.exists():
            subprocess.run(['curl','-fsSL','--retry','3',url,'-o',str(p)],check=True)
        if reg:assert reg[i]['sha256']==digest(p)
        with fits.open(p) as z:
            assert len(z)==2
            for hdu in z:
                assert hdu.verify_checksum()==1 and hdu.verify_datasum()==1
            h=z[0].header
            assert h['SPECSYS']=='TOPOCENT' and h['ESO INS SLIT1 NAME']=='w_0.2'
            # Source positions are header pointings at the epoch in degrees.
            pos=SkyCoord(float(r['s_ra'])*u.deg,float(r['s_dec'])*u.deg)
            corr=pos.radial_velocity_correction(obstime=Time(t,format='mjd',scale='utc'),location=loc).to_value(u.km/u.s)
            sources=sorted(set(h[a] for a in h if re.fullmatch('PROV[0-9]+',a) and 'CRIRE.' in h[a]))
            assert not (seen&set(sources)),(i,sources)
            seen.update(sources)
            infos.append(dict(id=i,epoch=k,target=r['target_name'],role=role,product=aid,url=url,sha256=digest(p),bytes=p.stat().st_size,
                start=r['t_min'],end=r['t_max'],t=t,dt_minutes=1440.*(t-days[k]),
                berv=corr,rel=float(curve(t)),input_count=len(sources),input=' '.join(sources),checksums=2))
            d=z[1].data[0]
            for name in arr:arr[name].append(d[name].reshape(21,2048))
    assert len({r['sha256'] for r in infos})==39
    write('index',infos)
    a={k:np.array(v) for k,v in arr.items()}
    assert np.all(np.diff(a['WAVE'],axis=-1)>0.)
    assert (a['ORDER']==a['ORDER'][0,:,0][None,:,None]).all()
    assert (a['DETEC']==a['DETEC'][0,:,0][None,:,None]).all()
    for k in range(9):
        selected=[r for r in infos if r['epoch']==k]
        b=[r for r in selected if r['role']=='B']
        assert len(b)==len(selected)-2
        print('epoch',k,len(b),np.mean([r['berv'] for r in b]),np.mean([r['rel'] for r in b]),np.ptp([r['rel'] for r in b]))
    for i,w in enumerate(a['WAVE'][0]):
        print(i,'order',a['ORDER'][0,i,0],a['DETEC'][0,i,0],round(w[0],1),round(w[-1],1),
             *[round(np.nanmedian(a['FLUX'][j,i]/a['ERR'][j,i]),1) for j in (0,1,30)])
    print('qual',np.unique(a['QUAL'],return_counts=True))
    np.savez_compressed(F/'combined.npz',**a)
if __name__=='__main__':build('--fetch' in sys.argv)

