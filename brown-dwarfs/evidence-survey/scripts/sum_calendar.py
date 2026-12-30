"""Site windows for a controlled comparison of the absolute astrometry test.
Only base-image targets with two tested stellar hypotheses and saved chains.
No scheduling or sensitivity claim. Body positions use the built-in ephemeris.
"""
from pathlib import Path
import datetime as dt, csv
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_sun, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
iers.conf.auto_max_age=None
D=Path(__file__).resolve().parents[1]
def rows(path):
    with (D/path).open() as fp:return list(csv.DictReader(fp))
def add(z,base,windows=False):
    k=z['id'];hd='pztel' if k=='174429' else k
    r=rows('provenance/gaia/'+hd+'_qc.csv')[0]
    assert r['source_id']==z['A_id']
    a,d=float(r['ra0']),float(r['dec0'])
    star=SkyCoord(a*u.deg,d*u.deg)
    ra,dec=np.deg2rad([a,d])
    east=np.r_[-np.sin(ra),np.cos(ra),0.]
    north=np.r_[-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)]
    normal=np.cross(east,north)
    def vector(t):
        return get_body_barycentric('earth',t,ephemeris='builtin').xyz.to_value(u.au).T
    site='Maunakea' if d>0 else 'Paranal'
    lat,lon,h=(19.826,-155.478,4160) if site=='Maunakea' else (-24.627,-70.404,2635)
    loc=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,h*u.m)
    threshold=30. if d < -70 else 40.
    mid=dt.datetime(2027,3,20)+dt.timedelta(days=round(((a-180)%360)*365.25/360))
    if mid<dt.datetime(2027,5,1):mid+=dt.timedelta(days=365)
    # Use only the geometry, before inspecting any satellite response.
    offsets=([-70,-44,-25,6,36,68],[-67,-27,-5,32,65],[-63,-39,3,26,69])
    desired=[mid+dt.timedelta(days=round(365.25*i)+q) for i,day in enumerate(offsets) for q in day]
    seasons=[i+1 for i,day in enumerate(offsets) for q in day]
    assert len(desired)==16
    plans=[]
    for j,(when,s) in enumerate(zip(desired,seasons)):plans.append(('three',s,when))
    # Two years of six measurements. Share the first six dates with
    # the longer campaign. Do not multiply results between calendars.
    for j,q in enumerate([*offsets[0],-67,-37,-10,18,43,65]):
        plans.append(('two',j//6+1,mid+dt.timedelta(days=q+365*(j//6))))
    if windows:
        plans=[('window',i+1,mid+dt.timedelta(days=round(365.25*i)+q)) for i in range(4)
                    for q in range(-136,137,4) if mid+dt.timedelta(days=round(365.25*i)+q)>=dt.datetime(2027,2,1)]
        base=[]
    # Choose best elevation with 30 minutes' dark sky each side.
    unique=sorted(set(v[2] for v in plans))
    dates=Time(unique,location=loc,scale='utc')[:,None]+(np.arange(-6.,6.1,.25)-lon/15.)[None]*u.hour
    frame=AltAz(obstime=dates,location=loc,pressure=0.*u.hPa)
    alt=star.transform_to(frame).alt.deg
    sun=get_sun(dates).transform_to(frame).alt.deg
    selected={}
    for i,day in enumerate(unique):
        above=(alt[i]>=threshold)&(sun[i]<-18.)
        valid=np.convolve(above.astype(int),np.ones(5),'same')==5
        if windows and not valid.any():continue
        assert valid.any(),(k,day,alt[i][sun[i]<-18].max())
        j=np.argmax(np.where(valid,alt[i],-100.))
        window=slice(j-2,j+3)
        selected[day]=(dates[i,j],min(alt[i,window]),max(sun[i,window]))
    if windows:
        plans=[p for p in plans if p[2] in selected]
        assert all(sum(p[1]==j for p in plans)>19 for j in range(1,5))
    # Replay the earlier campaign dates as a second cadence when present.
    stamp=[selected[day][0].isot for label,s,day in plans]
    items=[dict(program=name,season=s,site=site,min_alt=selected[day][1],max_sun=selected[day][2])
                          for name,s,day in plans]
    for row in base:
        if row['hd']==k and row['mode'] in ('w12_2','w16_3'):
            assert int(row['meets'])==1
            items.append(dict(program=row['mode'],season=int(row['season']),site=row['site'],
                              min_alt=float(row['elevation_min']),max_sun=float(row['sun_max'])))
            stamp.append(row['mid_utc'])
    times=Time(stamp,scale='utc')
    xyz=vector(times.tdb)
    t=times.tdb.mjd+xyz@normal*499.004783836/86400.
    a0=[]
    for i,row in enumerate(items):
        q=dict(hd=k,system=z['system'],A_id=r['source_id'],utc=stamp[i],bmjd=t[i],**row)
        for lag,label in [(0,'zero'),(1,'plus1'),(-1,'minus1'),(7,'plus7'),(-7,'minus7')]:
            # All lags are barycentric days. The shifted absolute camera
            # exposures are timing diagnostics with no site constraints.
            q[label+'_e']=0.;q[label+'_n']=0.
        if windows:q={h:v for h,v in q.items()if not h.startswith(('plus','minus'))}
        a0.append(q)
    for lag,label in [(0,'zero'),(1,'plus1'),(-1,'minus1'),(7,'plus7'),(-7,'minus7')]:
        if windows and lag:continue
        x=t+lag
        for _ in range(3):
            v=vector(Time(x,format='mjd',scale='tdb'))
            x=t+lag-v@normal*499.004783836/86400.
        if not lag:assert np.max(abs(x-times.tdb.mjd))<1.e-8
        for j,q in enumerate(a0):
            q[label+'_e']=-v[j]@east;q[label+'_n']=-v[j]@north
    print(k,site,min(x['min_alt'] for x in items),len(a0),flush=True)
    return a0
def run(windows=False):
    d=[r for r in rows('results/overview.csv') if r['sample']=='Imaging' and (D/'inputs'/(r['id']+'.npz')).is_file() and r['id']!='42581']
    assert len(d)==14
    base=rows('inputs/campaigns.csv')
    result=[t for r in d for t in add(r,base,windows)]
    assert windows or len(result)==560
    if windows:
        assert min(float(t['min_alt'])-(30. if t['hd']=='206505'else 40.)for t in result)>=0.
        assert max(float(t['max_sun'])for t in result)<-18.
    name='sum_windows.csv'if windows else 'sum_dates.csv'
    with (D/'inputs'/name).open('w',newline='')as fp:
        w=csv.DictWriter(fp,list(result[0]));w.writeheader();w.writerows(result)
if __name__=='__main__':
    import sys
    run('--windows'in sys.argv)
