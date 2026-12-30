"""Plausible single-site windows for LP 312-49, in UTC.

One block refers to 90 minutes of B, with a short A reference in a
total 2-hour window including an allowance for readout and pointing.
This is a geometry calculation. It says nothing about telescope access.
"""
from select_list import *
import numpy as np
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun,get_body
from astropy import units as u
from astropy.utils import iers
import datetime as dt
OUT=P/'keck_joint'/'design'
def geometry():
    iers.conf.auto_download=False
    iers.conf.auto_max_age=None
    table=iers.IERS_A.open(str(D/'surveys/eop_prediction.txt'))
    iers.earth_orientation_table.set(table)
    site=EarthLocation.from_geodetic(-155.4783*u.deg,19.8283*u.deg,4160.*u.m)
    src=next(r for r in rd(P/'input/perspective.csv')if r['source_id']=='692611412610605440')
    years=2027.15-float(src['ref_epoch'])
    dec=float(src['dec'])+float(src['pmdec'])*years/3.6e6
    ra=float(src['ra'])+float(src['pmra'])*years/3.6e6/np.cos(np.radians(dec))
    star=SkyCoord(ra*u.deg,dec*u.deg)
    dates=[dt.date(2027,1,5)+dt.timedelta(days=i)for i in range(116)]
    t=Time([d.isoformat()for d in dates],format='iso',scale='utc')
    min0=np.arange(4*60,17*60+5,15)
    utc=Time(t.jd[:,None]+min0[None,:]/1440.,format='jd',scale='utc',location=site)
    context=AltAz(obstime=utc,location=site,pressure=0.*u.bar)
    alt=star.transform_to(context)
    sun=get_sun(utc).transform_to(context)
    moon=get_body('moon',utc).transform_to(context)
    sep=moon.separation(alt).deg
    flag=(alt.alt.deg>=40.)&(alt.alt.deg<=84.)&(sun.alt.deg<=-18.)&(sep>=25.)
    good=np.lib.stride_tricks.sliding_window_view(flag,9,axis=1).all(axis=2)
    i,j=np.nonzero(good);j=j+4
    print(len(dates),len(i),len(set(i)),flush=True)
    mid=utc[i,j]
    bjd=(mid.tdb+mid.light_travel_time(star)).jd
    berv=star.radial_velocity_correction(obstime=mid).to_value(u.km/u.s)
    records=[]
    for m,(a,b)in enumerate(zip(i,j)):
        r=slice(b-4,b+5)
        records.append(dict(i=m,day=a,date=dates[a].isoformat(),local_evening=(dates[a]-dt.timedelta(days=1)).isoformat(),
              mid_utc=mid[m].isot[:16]+'Z',start_utc=utc[a,b-4].isot[:16]+'Z',end_utc=utc[a,b+4].isot[:16]+'Z',
              bjd=bjd[m],berv=berv[m],minute=min0[b],alt=alt.alt.deg[a,b],az=alt.az.deg[a,b],
              min_alt=min(alt.alt.deg[a,r]),max_sun=max(sun.alt.deg[a,r]),min_moon=min(sep[a,r])))
    OUT.mkdir(exist_ok=True)
    save(OUT/'windows.csv',records)
if __name__=='__main__':geometry()
