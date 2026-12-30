"""Reconstruct time systems and exposure links for the RV tests."""
from select_list import *
import numpy as np,hashlib,sys
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
import astropy.units as u
from astropy.io import fits
from astropy.utils import iers
iers.conf.auto_download=False
F=P/'esovel'
root=Path(sys.argv[1]) if len(sys.argv)>1 else S.parents[3]/'dwarfs'/'data'/'combined'
def numeric(x):
    return np.nan if not x else float(x)
def archived():
    E=D/'surveys'/'eop_rv.txt'
    if len(sys.argv)>2:
        data=Path(sys.argv[2]).read_bytes().splitlines(keepends=True)
        E.write_bytes(b''.join(s for s in data if 52650.<float(s[7:15])<61451.))
    iers.earth_orientation_table.set(iers.IERS_A.open(str(E)))
    pr=rd(F/'primary.csv');loc=rd(D/'surveys/hcatW.csv')
    anchors=rd(F/'calibrations.csv')
    A={r['src']:r for r in anchors}
    L={r['adp_dpid']:r for r in loc}
    H={x['source_id']:x for x in rd(P/'input/perspective.csv')}
    targets={s['key']:H[s['a_id']]for s in rd(P/'targets.csv')}
    out=[]
    for r in pr:
        if r['use']!='1':continue
        src=r['src'];d=targets[r['key']]
        if src in A:
            meter=A[src]['meter']
        elif src in L:
            meter=L[src]['ins_det1_tmmean']
        else:
            h=fits.getheader(D/'surveys/ccf'/r['product'])
            meter=h['ESO QC TMMEAN USED']
        t=numeric(r['mjd'])+numeric(r['t_exp'])*float(meter)/86400.
        assert .02<float(meter)<.98
        cfg=r['label']
        if r['instr']=='HARPS':
            cfg='H1' if t<57175. else ('H2' if t<58931. else ('H3' if t<59700. else 'H4'))
        age=numeric(A.get(src,{}).get('wave_days',''))
        flag=A.get(src,{}).get('qc','')
        issue='stale' if age>3. else 'failed' if flag=='FAILED'else 'ccf'if r['key']=='w14'and cfg=='H1'and (float(r['fwhm'])>10. or float(r['contrast'])<20.)else ''
        tel=r['instr']=='ESPRESSO'
        out.append(dict(key=r['key'],src=r['src'],station=r['label'],cfg=cfg,mask=r['mask'],variant=r['variant'],version=r['version'],
            lon=-70.405 if tel else -70.7345,lat=-24.627 if tel else -29.2584,height=2635. if tel else 2400.,
            ra=d['ra'],dec=d['dec'],pmra=d['pmra'],pmdec=d['pmdec'],utc_mjd=t,meter=meter,exposure=r['t_exp'],stamp=r['bjd'],
            issue=issue,flag=flag,wave_days=age,rv=r['vm_s'],err=r['sm_s'],bis=r['bis'],fwhm=r['fwhm'],contrast=r['contrast'],
            snr=r['snr'],berv=r['berv'],drift=r['drift']))
    def col(q):return np.array([numeric(r[q])for r in out])
    obs=EarthLocation.from_geodetic(col('lon')*u.deg,col('lat')*u.deg,col('height')*u.m)
    t=Time(col('utc_mjd'),format='mjd',scale='utc',location=obs)
    dt=t.jyear-2017.5
    dec=col('dec')+np.nan_to_num(col('pmdec'))*dt/3.6e6
    ra=col('ra')+np.nan_to_num(col('pmra'))*dt/3.6e6/np.cos(np.deg2rad(dec))
    target=SkyCoord(ra*u.deg,dec*u.deg)
    light=t.light_travel_time(target,kind='barycentric',ephemeris='builtin')
    bjd=(t.tdb+light).jd
    TT=(t.tdb.jd-t.utc.jd)*86400.
    for i,r in enumerate(out):
        off=(bjd[i]-float(r['stamp']))*86400.
        shift=TT[i] if r['station'].startswith('H')else 0.
        r.update(bjd=bjd[i],clock_delta=off,clock_model=shift,check=off-shift,ser='',ser_err='',ser_dt='',ser_crx='',ser_bis='',ser_na='',ser_ha='')
    return out
def extras(out):
    g=[r for r in out if r['key']=='w14'and r['station'].startswith('H')]
    meta=[]
    for p in sorted((root/'HIP54597').glob('HIP54597_HARPS*.dat')):
        a=p.read_text().splitlines();meta.append(dict(name=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),n=len(a)-1))
        for s in a[1:]:
            m=dict(zip(a[0].split(),map(float,s.split())))
            tc=m['BJD']
            r=min(g,key=lambda r:abs(r['bjd']-tc))
            assert r['ser']=='' and abs(r['bjd']-tc)<.002
            assert abs(m['BIS']-float(r['bis']))<1.e-6
            r.update(ser=m['RV'],ser_err=m['eRV'],ser_dt=(tc-r['bjd'])*86400.,ser_crx=m['CRX'],ser_bis=m['BIS'],
                ser_na=m['NaD1'],ser_ha=m['Halpha'])
    assert sum(m['n']for m in meta)==57
    save(F/'duplicates.csv',meta)
def main():
    out=archived()
    for label in sorted({r['cfg']for r in out}):
        d=[r for r in out if r['cfg']==label]
        print(label,len(d),'offset',np.round(np.percentile([r['clock_delta']for r in d],[0,50,100]),2),
              'adjusted',np.round(np.percentile([r['check']for r in d],[0,50,100]),2))
    save(F/'timings.csv',out)
    extras(out)
    d=[r['ser_dt']for r in out if r['ser_dt']!='']
    assert max(map(abs,d))<.5
    assert max(abs(r['check'])for r in out)<12. and max(abs(r['check'])for r in out if r['station']=='ESP')<.05
    print('SERVAL',len(d),np.percentile(d,[0,50,100]))
    save(F/'velocities.csv',out)
if __name__=='__main__':main()
