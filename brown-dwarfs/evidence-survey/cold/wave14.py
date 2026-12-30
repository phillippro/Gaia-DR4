"""Time, calibration and line windows from published ESO object spectra.
Fetch the public HARPS tar files and ESPRESSO 1D science products before
running. The windows are in Angstrom in air on barycentric input axes.
"""
from rvs_eso import *
import datetime,tarfile,io
import numpy as np
from astropy.io import fits
from rv_metrology import KEYS,reference
OUT=P/'spectra14';OUT.mkdir(exist_ok=True)
def manifest(root,keys=('w07','w14'),count=126):
    m={r['src']:r for r in rd(D0/'primary.csv')if r['use']=='1'}
    data=[]
    for v in selected():
        if v['key']not in keys or v['instrument_name']=='NIRPS':continue
        uid=v['parent'];rec=m[uid]
        p=SRC/'datalink'/(uid+'.xml')
        links=list(read(p))
        if v['instrument_name']=='HARPS':
            a=next(r for r in links if r['eso_origfile'].endswith('.tar')and 'HARP'in r['eso_origfile'])
            path='hrlate'if rec['label']=='Hlate'else ('h14pre' if v['key']in ('w07','w14')else 'h25set')
            name=a['access_url'].split('/')[-1]+'.tar'
        else:
            a=next(r for r in links if r['semantics']=='#this')
            path='e14s1';name=uid+'.fits'
        data.append(dict(key=v['key'],src=uid,ins=v['instrument_name'],name=name,dir=path,uri=a['access_url'],size=a['content_length'],
                         xmlSHA=sha(p),released=v['released'],bjd=rec['bjd'],rv=rec['rv'],mjd=rec['mjd'],mask=rec['mask'],date=rec['product']))
    assert len(data)==count==len({v['uri']for v in data})
    save(OUT/'manifest.csv',data)
def harps(p,r):
    with tarfile.open(p)as h:
        c=next(s for s in h.getnames()if s.endswith('_ccf_'+r['mask']+'_A.fits'))
        a=next(s for s in h.getnames()if s.endswith('_s1d_A.fits'))
        cc=h.extractfile(c).read();ob=h.extractfile(a).read()
    hdr=fits.getheader(io.BytesIO(cc))
    assert abs(hdr['ESO DRS BJD']-float(r['bjd']))<2.e-7
    assert abs(hdr['ESO DRS CCF RVC']-float(r['rv']))<2.e-6
    z=dict(src=r['src'],ccf=c,ccfSHA=hashlib.sha256(cc).hexdigest())
    z.update({k:hdr.get(q,'')for k,q in KEYS.items()})
    for tag in ['ref','wave']:z[tag+'_days']=reference(z['when'],z[tag])
    with fits.open(io.BytesIO(ob))as hd:
        h=hd[0];cal=h.header
        assert cal['CTYPE1'].lower()=='angstrom'and abs(cal['CDELT1']-.01)<1.e-7
        assert abs(cal['ESO DRS BJD']-float(r['bjd']))<2.e-7
        assert cal['ESO DRS CAL TH FILE']==z['wave']
        y=h.data.astype(float)
        x=cal['CRVAL1']+cal['CDELT1']*(np.arange(len(y))+1.-cal.get('CRPIX1',1.))
        ok=np.isfinite(y)
        err=np.full(len(y),np.nan)
        xsha=hashlib.sha256(ob).hexdigest()
        z.update(file=a,memberSHA=xsha,checksum=cal.get('CHECKSUM',''),datasum=cal.get('DATASUM','').strip()if isinstance(cal.get('DATASUM',''),str)else cal['DATASUM'])
        if z['checksum']:assert h.verify_checksum()==1 and h.verify_datasum()==1
    return x,y,err,ok,y,z
def espresso(p,r):
    z=dict(src=r['src'],ccf='',ccfSHA='',file=p.name,memberSHA=sha(p))
    with fits.open(p)as f:
        assert f[0].header['SPECSYS']=='BARYCENT'and f[0].header['OBJECT']=='HIP54597'
        assert abs(f[0].header['MJD-OBS']-float(r['mjd']))<.00005
        assert all(h.verify_checksum()==1 and h.verify_datasum()==1 for h in f)
        z.update(checksum=' '.join(h.header['CHECKSUM']for h in f),datasum=' '.join(str(h.header['DATASUM'])for h in f))
        d=f[1].data
        x,y,e,flg,el=[d[name].reshape(-1).copy()for name in ['WAVE_AIR','FLUX','ERR','QUAL','FLUX_EL']]
        valid=np.isfinite(y+e)&(e>0)&(flg==0)
    return x,y,e,valid,el,z
def windows(x,y,e,valid,el,r):
    # Store continuous reference and activity bands, plus moderate-sized
    # windows of the optical line spectrum for independent relative RVs.
    vel=51.75 if r['key']=='w14'else float(r['rv'])
    a=x/(1.+vel/299792.458)
    assert np.all(np.diff(x)>0)and a[0]<3850. and a[-1]>6610.
    band=np.zeros(len(a),bool)
    for lo,hi in [(3889.,3913.),(3926.,3942.),(3961.,3976.),(3989.,4013.),(4836.,4889.),(5160.,5198.),(5245.,5300.),
                  (5340.,5418.),(5490.,5580.),(5710.,5762.),(5870.,5916.),(6122.,6177.),(6400.,6453.),(6540.,6588.)]:
        l,u=np.searchsorted(a,[lo,hi]);band[l:u]=True
    i=np.where(band)[0]
    return dict(w=a[i],f=y[i].astype('f'),e=e[i].astype('f'),ok=valid[i],el=el[i].astype('f'),vel=vel,src=r['src'])
def run(root,partial,count=126,nhar=100):
    out=[];tone=[];folder=OUT/'windows'
    folder.mkdir(exist_ok=True)
    for r in rd(OUT/'manifest.csv'):
        p=root/r['dir']/r['name'];fn=folder/(r['src']+'.npz')
        if partial and not p.is_file():continue
        assert p.stat().st_size==int(r['size'])
        ck=fn.with_suffix('.csv')
        if ck.is_file()and fn.is_file():
            z=rd(ck)[0]
            assert z['digest']==sha(p) and z['windowSHA']==sha(fn)
        else:
            x,y,e,m,el,z=(harps if r['ins']=='HARPS'else espresso)(p,r)
            a=windows(x,y,e,m,el,r)
            z.update(key=r['key'],ins=r['ins'],digest=sha(p),n=len(y),ok=m.sum(),nwin=len(a['w']),finite=a['ok'].sum(),air0=x[0],air1=x[-1])
            np.savez_compressed(fn,**a)
            z['windowSHA']=sha(fn)
            save(ck,[z])
        out.append(z)
        if z['ins']=='HARPS'and (z.get('wave_days','')!=''and float(z['wave_days'])>1. or z['qc']=='FAILED'):
            tone.append((z['when'],z['qc'],z['wave_days']))
    assert partial or len(out)==count
    if len(out)==count or partial:
        save(OUT/('partial.csv'if partial else 'measured.csv'),out,list(dict.fromkeys(k for r in out for k in r)))
    har=[s for s in out if s['ins']=='HARPS']
    if len(har)==nhar:
        save(OUT/'lamps.csv',har,list(dict.fromkeys(k for r in har for k in r)))
    print(len(out),tone[:15])
if __name__=='__main__':
    root=Path(sys.argv[1]);acts=sys.argv[2:]
    if 'manifest'in acts:manifest(root)
    if 'partial'in acts or 'full'in acts:run(root,'partial'in acts)
