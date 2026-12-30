"""Predict parallax factors for a hypothetical absolute position of A.
Use the built-in geocentric ephemeris. For nonzero lag the displacement
is defined in barycentric days. Keep the original dates unmodified.
"""
from pathlib import Path
import numpy as np, csv
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.utils import iers
import astropy.units as u
iers.conf.auto_download=False
iers.conf.auto_max_age=None
D=Path(__file__).resolve().parent
def make():
    with np.load(D/'astro'/'cd_astrometry.npz') as f:a,d=np.deg2rad(f['coord'][0])
    east=np.r_[-np.sin(a),np.cos(a),0.]
    north=np.r_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]
    n=np.cross(east,north)
    unit=np.stack([east,north,n])
    np.testing.assert_allclose(unit@unit.T,np.eye(3),atol=1.e-10)
    with open(D/'design_dates.csv') as f:dates=list(csv.DictReader(f))
    t0=np.array([float(k['bjd']) for k in dates])
    rows=[]
    for lag in [0.,1./24,1.,3.,7.,30.,-1./24,-1.,-3.,-7.,-30.]:
        t=t0+lag
        x=t.copy()
        for _ in range(4):
            xyz=get_body_barycentric('earth',Time(x,format='jd',scale='tdb'),ephemeris='builtin').xyz.to_value(u.au).T
            delay=xyz@n*499.004783836/86400.
            x=t-delay
        if lag==0.:
            dt=Time([k['utc'] for k in dates],scale='utc').tdb.jd-x
            assert max(abs(dt))*86400.<.060
        for j,z in enumerate(xyz):
            rows.append(dict(i=j,lag=lag,t0=t0[j],bjd=t[j],tdb=x[j],e=-z@east,n=-z@north))
    with open(D/'sum_frame.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print(len(rows),'parallax factors')
if __name__=='__main__':make()
