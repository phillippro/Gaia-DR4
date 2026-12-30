"""Light curves from the IRSA ZTF-LC service for the TESS validation fields."""
from select_list import *
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as u
import numpy as np,hashlib,subprocess,sys
from collections import defaultdict
from urllib.parse import unquote
U=P/'ffi';A=D/'field'/'other'
MAP={'w23C':'1501955152948739200','w30C':'1938529541978912768','w30D':'1938530332252889088',
     'w33C':'1566379108337310976','w33D':'1566378769035512064'}
def src(k,site):
    targets=rd(P/'targets.csv')
    if site in 'AB':i=next(v for v in targets if v['key']==k)[site.lower()+'_id']
    else:i=MAP[k+site]
    return next(v for v in rd(D/'field'/'cohosts.csv')if v['source_id']==i)
def readobs(q):
    key=q['key'];site=q['site'];tag=key+site
    name=tag+'_ztf.csv'
    path=A/name
    if not path.exists():
        temp=path.with_suffix('.part')
        subprocess.run(['curl','-fL','-sS','--max-time','250','--retry','1','-o',str(temp),q['url']],check=True)
        assert temp.read_text()[:9]=='oid,expid'
        temp.rename(path)
    v=rd(path);info=src(key,site)
    ra,dec=np.deg2rad([float(info[k]) for k in ('ra','dec')])
    x,y=map(float,unquote(q['url']).split('CIRCLE ')[1].split()[:2])
    assert np.linalg.norm([ra,dec]-np.deg2rad([x,y]))<1.e-7
    d=dict(**q,id=info['source_id'],n=len(v),bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),file=name)
    if not v:return d,{},[]
    assert all('catflags'in a for a in v)
    val=lambda k:np.array([float(r[k])for r in v])
    m=val('mjd');h=val('hjd');exp=val('exptime')
    # In the delivered tables the heliocentric date and the raw MJD
    # differ by the heliocentric delay plus half of the integration.
    # Test this against solar-system states before using the HJD.
    dt=Time(m+.5*exp/86400.,format='mjd',scale='utc')
    n=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
    pos=lambda k:n@get_body_barycentric(k,dt).xyz.to_value(u.km)/299792.458
    sun=pos('sun')
    earth=pos('earth')
    dev=(h-dt.jd)*86400.-(earth-sun)
    bt=h-2457000.+(dt.tdb.jd-dt.jd)+sun/86400.
    # Independent check against the geocentric correction. Earth
    # radius contributes at most approximately 0.022 light seconds.
    test=((dt.tdb.jd-2457000.)-bt)*86400.+earth
    clock=np.max(abs(test))
    d.update(hjd_mjd=np.median(dev+.5*exp),exptime=np.median(exp),offset=np.median(dev),
             max_offset=np.max(abs(dev)),max_bjd=clock,min_btjd=bt.min(),max_btjd=bt.max())
    assert max(abs(dev))<.2 and clock<.2,(tag,d)
    year=2000.+(bt+2457000.-2451545.)/365.25-2017.5
    err1=(val('ra')-np.rad2deg(ra))*3600.*np.cos(dec)-year*float(info['pmra']or 0.)/1000.
    err2=(val('dec')-np.rad2deg(dec))*3600.-year*float(info['pmdec']or 0.)/1000.
    sep=np.hypot(err1,err2)
    oid=np.array([int(r['oid'])for r in v],np.int64)
    exid=np.array([int(r['expid'])for r in v],np.int64)
    band=np.array([r['filtercode'] for r in v])
    r=val('mag');e=val('magerr');flags=val('catflags')
    base=(sep<1.5)&(flags==0)&np.isfinite(r+e+bt)&(e>0.)&(e<.50)&(val('airmass')>0.)
    # In the case of multi-object duplicates prefer the closest object.
    chosen={}
    for j in np.argsort(sep):
        if base[j]:chosen.setdefault(exid[j],j)
    sel=np.zeros(len(v),bool);sel[list(chosen.values())]=True
    rows=[]
    for i in np.unique(oid):
        ix=oid==i;j=sel&ix
        b=band[ix][0];assert set(band[ix])=={b}
        r0=r[j]
        rows.append(dict(key=key,site=site,id=info['source_id'],oid=i,band=b,n=sum(ix),good=sum(j),flagged=sum((flags!=0)&ix),
                         dmed=np.median(sep[ix]),max_sep=np.max(sep[ix]),median=np.median(r0)if len(r0)else '',
                         sigma=np.median(e[j])if len(r0)else '',mad=1.4826*np.median(abs(r0-np.median(r0))) if len(r0)else '',
                         median_airmass=np.median(val('airmass')[ix])))
    d.update(kept=sel.sum(),objects=len(rows),flagged=sum(flags!=0),overlap=sum(base)-sum(sel),med_sep=np.median(sep),
             n_outside=sum(sep>=1.5),included_spread=max(sep[sel],default=0.))
    a=np.flatnonzero(sel);idx=a[np.argsort(bt[a])]
    columns=dict(oid=oid,expid=exid,t=bt,band=band,m=r,e=e,exposure=exp,offset=sep)
    for c in ('chi','sharp','limitmag','magzp','magzprms','clrcoeff','airmass','programid'):
        columns[c]=val(c)
    data={tag+'_'+k:v[idx]for k,v in columns.items()}
    return d,data,rows
def main():
    allrows=[];d=[];inputs={}
    first='ztf_initial.csv'if '--initial'in sys.argv else 'ztf_queries.csv'
    queries=[r for f in (first,'ztf_extra.csv')for r in rd(U/f)]
    for q in queries:
        stat,data,rows=readobs(q)
        print(q['key'],q['site'],stat['n'],stat.get('kept'),stat.get('offset'),stat.get('max_bjd'),flush=True)
        d.append(stat);inputs.update(data);allrows+=rows
    save(U/'ground_sources.csv',d,list(dict.fromkeys(k for r in d for k in r)))
    save(U/'ground_objects.csv',allrows)
    np.savez_compressed(U/'pack/ground.npz',**inputs)
if __name__=='__main__':main()
