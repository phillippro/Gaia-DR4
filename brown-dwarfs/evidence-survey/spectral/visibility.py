"""Generate possible Paranal dates, without using any velocities or fitted periods."""
from pathlib import Path
import csv,datetime as dt
import numpy as np
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation,get_sun,get_body,AltAz
from astropy.utils import iers
iers.conf.auto_download=False
iers.conf.auto_max_age=None
D=Path(__file__).resolve().parent
def calendar():
    with np.load(D/'astro'/'cd_astrometry.npz') as f:pos=f['coord'][1]
    obj=SkyCoord(*pos,unit='deg')
    loc=EarthLocation.from_geodetic(-70.404*u.deg,-24.627*u.deg,2635.*u.m)
    times=[dt.datetime(2027,m,d) for m in range(1,13) for d in (5,20)]
    t=Time(times,scale='utc',location=loc)[:,None]+np.arange(0.,10.10,.25)[None,:]*u.hour
    frame=AltAz(obstime=t,location=loc,pressure=0.*u.hPa)
    star=obj.transform_to(frame)
    sun=get_sun(t).transform_to(frame).alt.deg
    moon=get_body('moon',t,loc).transform_to(frame)
    angle=star.separation(moon).deg
    alt=star.alt.deg
    rows=[]
    for i,day in enumerate(times):
        feasible=(alt[i]>=40.)&(sun[i]<=-18.)&((angle[i]>=35.)|(moon.alt.deg[i]<0.))
        ok=np.convolve(feasible.astype(int),np.ones(5),'same')==5
        if not ok.any():continue
        j=np.argmax(np.where(ok,alt[i],-100.))
        s=t[i,j];bjd=(s.tdb+s.light_travel_time(obj)).jd
        r=slice(j-2,j+3)
        rows.append(dict(i=len(rows),date=day.date().isoformat(),utc=s.utc.isot,bjd=bjd,
           berv=obj.radial_velocity_correction(obstime=s).to_value(u.km/u.s),
           alt=alt[i,j],worst_alt=min(alt[i,r]),worst_sun=max(sun[i,r]),
           moon=moon.alt.deg[i,j],moon_sep=angle[i,j],moon_sep_min=min(angle[i,r]),airmass=star.secz.value[i,j]))
    with open(D/'design_dates.csv','w',newline='') as f:
        a=csv.DictWriter(f,list(rows[0]));a.writeheader();a.writerows(rows)
    print(len(rows),[r['date'][5:] for r in rows])
if __name__=='__main__':calendar()
