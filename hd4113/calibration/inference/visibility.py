"""Approximate geometric visibility and BJD at Magellan and Paranal, no weather assumptions."""
from datetime import date, timedelta
import json, csv
from pathlib import Path
import numpy as np
from astropy.time import Time, TimeDelta
from astropy.coordinates import EarthLocation, AltAz, SkyCoord, get_sun, get_body
from astropy import units as u
from astropy.utils import iers
iers.conf.auto_download=False
iers.conf.auto_max_age=None
iers.conf.iers_degraded_accuracy='warn'

OUTPUT=Path(__file__).resolve().parents[1]/'work'/'inference'
ORIGIN=date(2027,9,29)
LOCATIONS={
 'LCO': EarthLocation.from_geodetic(-70.6926*u.deg,-29.0146*u.deg,2380*u.m),
 'Paranal':EarthLocation.from_geodetic(-70.405*u.deg,-24.627*u.deg,2635*u.m)
}
TARGET=SkyCoord(10.802786349103785*u.deg,-37.9831881747796*u.deg)
OFFSETS=[-12,-6,-3,-1,1,3,6,12]
def visit_names(offsets=OFFSETS):
    return [str(ORIGIN+timedelta(days=int(i))) for i in offsets]

def visibility(site,dates):
    # A UT observing night starts at 22:00 on the preceding UTC calendar day.
    epochs=Time([day+'T00:00:00' for day in dates],format='isot',scale='utc',location=LOCATIONS[site])
    alltime=epochs[:,None]+np.arange(-120,661,5)[None,:]*u.min
    frame=AltAz(location=LOCATIONS[site],obstime=alltime,pressure=0*u.hPa)
    height=TARGET.transform_to(frame).alt.deg
    solar=get_sun(alltime).transform_to(frame).alt.deg
    valid=(height>40)&(solar<-18)
    if not valid.any(axis=1).all():raise ValueError('insufficient window')
    top=np.argmax(np.where(valid,height,-1),axis=1)
    center=epochs+5*u.h if site=='LCO' else alltime[np.arange(len(epochs)),top]
    cf=AltAz(location=LOCATIONS[site],obstime=center,pressure=0*u.hPa)
    obj=TARGET.transform_to(cf)
    sun=get_sun(center).transform_to(cf)
    moon=get_body('moon',center,location=LOCATIONS[site]).transform_to(cf)
    ltt=center.light_travel_time(TARGET,kind='barycentric',ephemeris='builtin')
    bjd=(center.tdb+ltt).jd
    results=[]
    for i,day in enumerate(dates):
        iv=alltime[i,valid[i]]
        assert 40<obj.alt.deg[i] and sun.alt.deg[i]<-18 and ((iv[-1]-iv[0]).to_value(u.min)+5)<=5*len(iv)+.1
        results.append(dict(site=site,UT_date=day,night_begins_local=str(date.fromisoformat(day)-timedelta(days=1)),
         start_UTC=iv[0].isot[:16],end_UTC=iv[-1].isot[:16],example_UTC=center[i].isot[:16],
         altitude_deg=round(obj.alt.deg[i],1),airmass=round(obj.secz.value[i],2),sun_alt_deg=round(sun.alt.deg[i],1),
         moon_separation_deg=round(obj.separation(moon).deg[i],1),moon_alt_deg=round(moon.alt.deg[i],1),
         BJD_TDB=round(bjd[i],7),barycentric_light_time_s=round(ltt.sec[i],2)))
    return results
def windows():
    all_dates=visit_names(range(-13,14))
    lco=visibility('LCO',all_dates)
    vlt=visibility('Paranal',['2027-07-15','2027-08-15','2027-09-15','2027-09-29','2027-10-15','2027-11-15','2027-12-15'])
    with (OUTPUT/'visibility.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(lco[0]));w.writeheader();w.writerows(lco+vlt)
    for row in lco+vlt:
        if row['UT_date'] in visit_names() or row['site']=='Paranal':
            print(*[row[key] for key in ('site','UT_date','start_UTC','end_UTC','example_UTC','altitude_deg','sun_alt_deg','moon_separation_deg')])
if __name__=='__main__':windows()
