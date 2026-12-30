"""Calibrated TESS full-frame images near the three close host pairs.

Pass a scratch folder for the FITS downloads. Query each listed sector
separately. All coordinates in the saved panel are zero-based. The
physical origin of TESS's detector grid is one-based and comes from
the alternate WCS on the FLUX column. No TESS catalogue light curve
is treated as a second measurement of these pixels.
"""
from select_list import *
from tri_prf import enclosing,root
from zipfile import ZipFile
import hashlib,io,json,numpy as np,sys,subprocess,os
from astropy.io import fits
from astropy.wcs import WCS
from itertools import product
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
OUT=P/'ffi';R=D/'field'/'tessprf'
CENTERS={'w23':(207.95533791,41.96205102),'w30':(351.39744871,46.13769307),'w33':(199.140143,57.60899576)}
MAST='https://mast.stsci.edu/tesscut/api/v0.1/'
def call(f,url):
    if not f.exists():
        tmp=f.with_suffix('.part')
        subprocess.run(['curl','-fL','-sS','--retry','2','--connect-timeout','14','--max-time','215','-o',str(tmp),url],check=True)
        assert tmp.stat().st_size>90
        tmp.rename(f)
def meta(k,s,cache):
    x,y=CENTERS[k]
    url=MAST+f'astrocut?ra={x}&dec={y}&y=11&x=11&units=px&sector={s}'
    p=cache/f'ffi_{k}_11_{s}.zip'
    return p,url
def field(k):
    x,y=CENTERS[k]
    q=MAST+f'sector?ra={x}&dec={y}'
    f=OUT/f'{k}_sectors.json'
    call(f,q)
    return json.loads(f.read_text())['results'],q
def references(cam,ccd,x,y):
    for (c,wx),(r,wy) in product(enclosing(np.clip(x,45.01,2091.99),[45,557,1069,1580,2092]),enclosing(np.clip(y,1.01,2047.99),[1,513,1025,1536,2048])):
        stamp={(1,1):0,(4,4):2,(4,2):2,(3,2):2}.get((cam,ccd),1)
        b=f'tess201910718190{stamp}-prf-{cam}-{ccd}-row{r:04d}-col{c:04d}.fits'
        yield dict(file=b,uri=root+f'cam{cam}_ccd{ccd}/'+b,row=r,col=c,camera=cam,ccd=ccd,coef=wx*wy)
def fetch_prf(z):
    p=R/z['file'];call(p,z['uri'])
    assert p.stat().st_size==230400,p
    with fits.open(p)as h:
        hdr=h[0].header
        assert all(hdr[a]==z[b]for a,b in zip(('CAM','CCD','CCD_CREF','CCD_RREF'),('camera','ccd','col','row')))
        assert hdr['VERSION']=='UPDATED_2.0'and hdr['CRPIX1P']==hdr['CRPIX2P']==59 and hdr['NSAMP']==9
        q=h[0].data
        assert q.shape==(117,117)and np.isfinite(q).all()and 78.<q.sum()<84.
    return dict(file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def sources(key,w,year):
    stars=rd(D/'field/cohosts.csv')
    a=next(x for x in rd(P/'targets.csv')if x['key']==key)
    catalog=[]
    for v in stars:
        ra,dec=float(v['ra']),float(v['dec'])
        if abs(CENTERS[key][0]-ra)>.09:continue
        ra+=float(v['pmra']or 0.)*(year-2017.5)/(3.6e6*np.cos(np.deg2rad(dec)))
        dec+=float(v['pmdec']or 0.)*(year-2017.5)/3.6e6
        x,y=w.all_world2pix([[ra,dec]],0)[0]
        if not (-3.5<x<13.5 and -3.5<y<13.5):continue
        role='A' if v['source_id']==a['a_id']else ('B'if v['source_id']==a['b_id']else 'field')
        if v['source_id']=='1938529473262751232':role='A2'
        catalog.append(dict(role=role,x=x,y=y,**v))
    order=dict(A=0,B=1,A2=2,field=3)
    catalog.sort(key=lambda u:(order[u['role']],float(u['phot_rp_mean_mag']or u['phot_g_mean_mag']or 30.)))
    assert [v['role']for v in catalog[:2]]==['A','B']
    return catalog
def prepare(k,item,cache,sector_url):
    sec=int(item['sector']);cam=int(item['camera']);ccd=int(item['ccd'])
    f,url=meta(k,sec,cache)
    call(f,url)
    with ZipFile(f) as z:
        files=[n for n in z.namelist()if n.endswith('.fits')]
        assert len(files)==1
        name=files[0];data=z.read(name)
    with fits.open(io.BytesIO(data))as h:
        assert len(h)==3 and all(a.verify_checksum()==1 for a in h)
        hdr=h[1].header
        assert hdr['TIMESYS']=='TDB' and int(hdr['BJDREFI'])==2457000
        assert hdr['SECTOR']==sec and hdr['CAMERA']==cam and hdr['CCD']==ccd
        assert hdr['TTYPE5']=='FLUX' and hdr['1CRP5P']==hdr['2CRP5P']==hdr['1CDL5P']==hdr['2CDL5P']==1
        start=np.array([hdr['1CRV5P'],hdr['2CRV5P']])
        R=h[1].data
        y=R['FLUX'];e=R['FLUX_ERR'];t=R['TIME'].astype(float);dt=hdr['TIMEDEL']
        assert y.shape[1:]==(11,11)
        stamp=np.isfinite(t)&(R['QUALITY']==0)
        good=stamp&np.all(np.isfinite(y+e)&(e>0),axis=(1,2))
        if not good.any()and k=='w33'and sec==16:
            assert start[1]>2048 and sum(stamp)==1118
            save(OUT/'excluded.csv',[dict(key=k,sector=sec,filename=name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),
                 n=len(t),quality=sum(stamp),used=0,reason='Detector edge, no complete image with finite errors',
                 y_origin=start[1],url=url,sector_url=sector_url)])
            return None,[],[]
        assert sum(good)>100 and np.min(np.diff(t[good]))>0.,(k,sec,sum(good))
        year=2000.+(2457000.+np.median(t[good])-2451545.)/365.25
        stars=sources(k,WCS(h[2].header),year)
        lab=dict(key=k,sector=sec)
        cat=[dict(**lab,**a)for a in stars]
        primary,companion=[np.array([u['x'],u['y']])for u in cat[:2]]
        assert np.linalg.norm(primary-5.)<1.5
        x,y0=primary+start
        prf=[dict(**lab,x=x,y=y0,**a)for a in references(cam,ccd,x,y0)]
        np.savez_compressed(OUT/f'{k}_{sec}.npz',time=t[good],dt=dt,index=np.flatnonzero(good),
                            cadence=R['CADENCENO'][good],y=y[good].astype('f'),e=e[good].astype('f'),
                            correction=R['TIMECORR'][good],orig=start,xy=np.array([[u['x'],u['y']]for u in stars]))
        entry=dict(**lab,camera=cam,ccd=ccd,filename=name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),
            n=len(t),quality=sum(stamp),used=sum(good),seconds=dt*86400.,start=t[good][0],end=t[good][-1],
            flags_nonzero=sum(R['QUALITY']!=0),xA=primary[0],yA=primary[1],xB=companion[0],yB=companion[1],sep=np.linalg.norm(primary-companion),
            x_origin=start[0],y_origin=start[1],projection_error=h[2].header.get('WCS_MSEP',''),sector_url=sector_url,url=url)
        print(k,sec,len(t),sum(good),start,np.round(primary,3),np.round(companion,3),len(stars),flush=True)
        return entry,cat,prf
def release(k,cache):
    total=[];details=[];req=[]
    maps,source=field(k)
    for z in maps:
        a,b,c=prepare(k,z,cache,source)
        if a is None:continue
        total.append(a);details.extend(b);req.extend(c)
    save(OUT/f'{k}_downloads.csv',total);save(OUT/f'{k}_source_map.csv',details)
    need={u['file']:u for u in req}
    save(OUT/f'{k}_requests.csv', list(need.values()))
    if os.getenv('SKIP_RESPONSE')=='yes':return
    response(k,total,req)
def response(k,total,req):
    need={u['file']:u for u in req}
    with ThreadPoolExecutor(max_workers=3)as pool:
        codes={u['file']:u['sha256'] for u in pool.map(fetch_prf,need.values())}
    lib={}
    for r in total:
        s=r['sector'];p=[u for u in req if u['sector']==s]
        assert len(p)==4 and abs(sum(u['coef']for u in p)-1.)<1.e-6
        lib[str(s)]=sum(z['coef']*fits.getdata(R/z['file'])for z in p)
    save(OUT/f'{k}_responses.csv',[dict(**r,sha256=codes[r['file']]) for r in req])
    np.savez_compressed(OUT/f'{k}_response.npz',**lib)
    print(k,len(lib),len(codes),'complete',flush=True)
if __name__=='__main__':
    for k in sys.argv[2:]:
        if sys.argv[1]=='response':
            g=rd(OUT/f'{k}_downloads.csv')
            h=[]
            for v in g:
                key=lambda a:float(v[a])
                s=int(v['sector'])
                x=key('xA')+key('x_origin')
                y=key('yA')+key('y_origin')
                h.extend(dict(key=k,sector=s,x=x,y=y,**z)for z in references(int(v['camera']),int(v['ccd']),x,y))
                v['sector']=s
            response(k,g,h)
        else:release(k,Path(sys.argv[1]))
