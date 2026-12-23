"""Geometrically visible nights for HIP 62350, for planning only.

Run OPENBLAS_NUM_THREADS=1 python cadence.py with NumPy and Astropy 8.0.3.
No network required. Times in date are LOCAL EVENING labels (UTC+8).
jyear is the UTC Julian year at the chosen mid-exposure, not BJD.
The assumed Lenghu site, flat horizon, no refraction, built-in ephemerides,
approximate Earth rotation from bundled IERS data and a fixed UTC offset
are sufficient for simulation. No weather or telescope allocation assumed.
"""
from pathlib import Path
import csv, datetime as dt
import numpy as np
from astropy.time import Time
from astropy.coordinates import EarthLocation, AltAz, SkyCoord, get_body, get_sun
from astropy.utils import iers
from astropy import units as u

ROOT = Path(__file__).resolve().parent
SITE = EarthLocation.from_geodetic(93.9*u.deg, 38.6*u.deg, 4000*u.m)
FIRST = dt.date(2027,1,1)
LAST = dt.date(2028,12,31)

def run():
    iers.conf.auto_download = False
    iers.conf.auto_max_age = None
    iers.conf.iers_degraded_accuracy = 'warn'
    with (ROOT/'../../parent.csv').open() as f:
        star = next(r for r in csv.DictReader(f) if int(r['hip']) == 62350)
    assert star['source_id']=='3927604694336986368'
    ra, dec, mura, mudec = [float(star[k]) for k in ('ra','dec','pmra','pmdec')]
    days = (LAST-FIRST).days+1
    # 15-minute samples from 18:00 through 08:00 China Standard Time.
    grid = np.arange(57)
    t = Time('2027-01-01T10:00:00', scale='utc') + (np.arange(days)[:,None]+grid/96).ravel()*u.day
    years = t.jyear
    # Proper motion alone suffices at the planning grid's resolution.
    target = SkyCoord((ra+(years-2017.5)*mura/(3.6e6*np.cos(np.deg2rad(dec))))*u.deg,
                      (dec+(years-2017.5)*mudec/3.6e6)*u.deg)
    sky = AltAz(obstime=t, location=SITE, pressure=0*u.hPa)
    aa = target.transform_to(sky)
    sun = get_sun(t).transform_to(sky)
    ok = (sun.alt.deg<=-18) & (aa.alt.deg>=35)
    idx = np.flatnonzero(ok)
    moon = get_body('moon', t[idx], location=SITE, ephemeris='builtin').transform_to(sky[idx])
    separation = aa[idx].separation(moon).deg
    # Approximate illuminated fraction from topocentric elongation.
    fraction = (1.-np.cos(sun[idx].separation(moon).rad))/2.
    # Ignore moonlight when below the horizon. Demand a larger angular
    # separation for a bright Moon to reduce scattered-light contamination.
    ok[idx] &= (moon.alt.deg<=0) | (separation>=np.where(fraction>=.8,60.,40.))
    ok = ok.reshape(days,-1)
    # Both endpoints and the midpoint must pass for a 30 min slot.
    allowed = ok[:,:-2] & ok[:,1:-1] & ok[:,2:]
    results = []
    for i in np.flatnonzero(allowed.any(axis=1)):
        choices = 1+np.flatnonzero(allowed[i])+i*len(grid)
        j = choices[np.argmax(aa.alt.deg[choices])]
        k = np.searchsorted(idx,j)
        assert idx[k]==j
        instant = t[j].to_datetime()
        if (instant+dt.timedelta(hours=8)).date()>LAST:
            continue
        results.append(dict(date=(FIRST+dt.timedelta(days=int(i))).isoformat(),
                    jyear=round(years[j],9), altitude=round(aa.alt.deg[j],3),
                    utc=instant.isoformat(timespec='minutes')+'Z',
                    local=(instant+dt.timedelta(hours=8)).isoformat(timespec='minutes')+'+08:00',
                    airmass=round(aa.secz.value[j],4), sun_alt=round(sun.alt.deg[j],3),
                    moon_alt=round(moon.alt.deg[k],3),moon_sep=round(separation[k],3),
                    moon_fraction=round(fraction[k],4), available_midpoints=len(choices)))
    with (ROOT/'nights.csv').open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=results[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(results)
    print('Viable local evenings:', len(results))
    for yr in ['2027','2028']:
        dates=[r['date'] for r in results if r['date'].startswith(yr)]
        print(yr,len(dates),dates[0],dates[-1])

if __name__=='__main__':
    run()
