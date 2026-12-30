"""Offline, approximate night geometry. UTC, no dome limits, moon or weather.
Generate the candidate calendar and BERV for Paranal, plus two-site checks for
the six-system schedules. Use center dates as labels, not as exact UT times.
"""
from pathlib import Path
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation,get_sun,AltAz
from astropy.utils import iers
import astropy.units as u
import numpy as np, csv, datetime, warnings
iers.conf.auto_download=False
iers.conf.auto_max_age=None
iers.conf.iers_degraded_accuracy='warn'
D=Path(__file__).resolve().parents[1]
def save(fn,r):
    with open(D/fn,'w') as f:
        w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
def rows(fn):return list(csv.DictReader(open(D/fn)))
def height(d,h,phi):
    return np.rad2deg(np.arcsin(np.sin(phi)*np.sin(d)+np.cos(phi)*np.cos(d)*np.cos(h)))
def geometry(coords,all_dates):
    result=[];dates=sorted(set(s for k in all_dates for s in all_dates[k]))
    di={s:i for i,s in enumerate(dates)}
    # One-hour blocks, screened at 12-min intervals. Use exact astropy AltAz
    # on selected CD visits below as an independent check of this quick screen.
    for site,phi,lam,alt in (('Paranal',-24.627,-70.404,2635.),('Maunakea',19.826,-155.478,4160.)):
        hr=-lam/15.+np.arange(-36,37)/5.
        jd=Time(dates,format='iso',scale='utc').jd[:,None]+hr[None,:]/24.
        t=Time(jd[:,::12],format='jd',scale='utc')
        solar=get_sun(t)
        q=np.deg2rad((280.46061837+360.98564736629*(jd-2451545.)+lam)%360)
        sr=np.unwrap(solar.ra.rad,axis=1);sd=solar.dec.rad
        interp=lambda v:np.array([np.interp(hr,hr[::12],x) for x in v])
        sun=height(interp(sd),q-interp(sr),np.deg2rad(phi))
        for k,arr in all_dates.items():
            if k=='CD' and site!='Paranal':continue
            a,d=np.deg2rad(coords[k])
            idx=[di[s] for s in arr]
            h=height(d,q[idx]-a,np.deg2rad(phi));ss=sun[idx]
            # Small buffers for precession and interpolation in initial screening.
            valid=(h>=35.6)&(ss<=-18.6)
            good=np.lib.stride_tricks.sliding_window_view(valid,7,axis=1).all(2)
            center=np.argmax(np.where(good,h[:,3:-3],-1000.),axis=1)+3
            loc=EarthLocation.from_geodetic(lam*u.deg,phi*u.deg,alt*u.m)
            ok=good.any(1)
            when=Time(jd[idx,center],format='jd',scale='utc',location=loc)
            when.precision=0
            hrstr=when.isot
            if k=='CD':
                # Evaluate the site velocity and barycentric timing for the Doppler test.
                obj=SkyCoord(coords[k][0]*u.deg,coords[k][1]*u.deg)
                bary=obj.radial_velocity_correction(obstime=when).to_value(u.km/u.s)
                bjd=(when.tdb+when.light_travel_time(obj)).jd
                ctx=AltAz(obstime=when,location=loc)
                h0=obj.transform_to(ctx).alt.deg
                s0=get_sun(when).transform_to(ctx).alt.deg
                assert np.all((s0[ok]<-18.)&(h0[ok]>35.))
            for j,s in enumerate(arr):
                r=dict(hd=k,site=site,calendar=s,mid_utc=hrstr[j] if ok[j] else '',
                       alt=round(float(h[j,center[j]]),1) if ok[j] else '',
                       sun=round(float(ss[j,center[j]]),1) if ok[j] else '',hours=round(.2*valid[j].sum(),1))
                if k=='CD':
                    if not ok[j]:continue
                    r.update(bjd=bjd[j],berv=bary[j],alt=round(h0[j],2),sun=round(s0[j],2))
                result.append(r)
    return result
def run():
    coords={r['hd']:(float(r['ra_deg']),float(r['dec_deg'])) for r in rows('inputs/visits.csv')}
    with np.load(D/'spectral'/'astro'/'cd_astrometry.npz') as f:coords['CD']=list(f['coord'][1])
    r=rows('inputs/pool.csv')+rows('inputs/visits.csv')+rows('inputs/planned.csv')
    days={k:sorted(set(s['calendar'] for s in r if s['hd']==k)) for k in coords}
    # Time for two new observing seasons, with the current window included.
    days['CD']=[str(datetime.date(2027,1,5)+datetime.timedelta(days=i)) for i in range(815)]
    out=geometry(coords,days)
    save('inputs/site.csv',[r for r in out if r['hd']!='CD'])
    save('spectral/site.csv',[r for r in out if r['hd']=='CD'])
    print('Eligible observing windows',sum(bool(r['mid_utc']) for r in out),len(out))
if __name__=='__main__':run()
