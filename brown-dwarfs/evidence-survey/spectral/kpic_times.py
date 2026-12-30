"""Verify the KPIC sequence independent of the reported velocities."""
from pathlib import Path
import numpy as np
import csv
from astropy.time import Time
from astropy.utils import iers
from astropy.coordinates import SkyCoord,EarthLocation
from astropy import units as u
D=Path(__file__).resolve().parent
def prepare():
    with (D/'kpic_night.csv').open() as f:
        rows=[v for v in csv.DictReader(f) if v['koaimtyp']=='object' and v['progid']=='O282'
              and 92.22<float(v['ra'] or 0)<92.42 and abs(float(v['dec'] or 0)+35.825)<.07]
    assert len(rows)==len(set(v['koaid'] for v in rows))==43
    sec=np.array([float(r['elaptime']) for r in rows])
    near=np.where(sec<90.,60.,120.)
    assert np.all(abs(sec-near)<1.01)
    assert np.all(near[:3]==60.) and np.all(near[3:]==120.)
    xy=SkyCoord(ra=92.33*u.deg,dec=-35.82567*u.deg)
    station=EarthLocation.from_geodetic(-155.4783,19.8263,height=4145.*u.m)
    iers.conf.auto_download=False
    with iers.earth_orientation_table.set(iers.IERS_A.open(str(D/'nods'/'finals2000A.all'))):
        t=Time([v['utdatetime'] for v in rows],format='iso',scale='utc',location=station)+sec*u.s/2.
        jd=(t.tdb+t.light_travel_time(xy)).jd
    assert np.all(np.diff(jd)>0.)
    # These labels follow the exposure lengths reported in Wang et al.
    # No separation or position angle in the header is used as astrometry.
    for r,w,z in zip(rows,near,jd):
        r.update(body='A' if w==60. else 'B',nominal_sec=w,bjd_tdb=z)
    with (D/'kpic_epochs.csv').open('w') as f:
        a=csv.DictWriter(f,list(rows[0]));a.writeheader();a.writerows(rows)
    for s in (60.,120.):
        t=jd[near==s];print(s,len(t),np.mean(t),np.ptp(t)*24.)
if __name__=='__main__':prepare()
