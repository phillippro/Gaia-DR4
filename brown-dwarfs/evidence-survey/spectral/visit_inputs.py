"""Replace both CD−35 2722 GRAVITY positions. Never stack both extractions.
Use the primary peak and its conditional cluster error augmented by half the
phase-reference bracket, retaining the measured covariance in east and north.
The joint likelihood separately allows night and shared offsets.
"""
import csv
from pathlib import Path
import numpy as np
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy import units as u
D=Path(__file__).resolve().parent
def main():
    F=D.parent/'gravity'/'astrometry'
    g=np.load(D/'astro'/'cd_astrometry.npz')
    ra,dec=g['coord'][1];star=SkyCoord(ra*u.deg,dec*u.deg,frame='icrs')
    def times(mjd):
        t=Time(mjd,format='mjd',scale='utc')
        return t.tdb.jd+(get_body_barycentric('earth',t).xyz.to_value(u.au)*star.cartesian.xyz.value[:,None]).sum(0)*499.004783836/86400.
    np.testing.assert_allclose(times(g['g_mjd']),g['g_jd'],atol=1e-8,rtol=0)
    out=[]
    for i,t in enumerate(['59859','60221']):
        a,=[r for r in csv.DictReader(open(F/('empirical_'+t+'.csv'))) if r['mode']=='bracket']
        b,=csv.DictReader(open(F/('quality_'+t+'.csv')))
        assert a['hd']==b['hd']=='cd' and a['night']==t
        assert abs(float(a['rho']))<1. and float(a['eE'])>0. and float(a['eN'])>0.
        j=times([float(a['mjd'])])[0]
        assert abs(j-g['g_jd'][i])<.001
        delta=np.array([float(a['east']),float(a['north'])])-g['g_xy'][i]
        assert abs(np.linalg.norm(delta)-float(b['delta_pub']))<1.e-7
        print(t,j,delta)
        out.append(dict(version='raw',night=t,jd=j,**{k:a[k] for k in 'east north eE eN rho mjd'.split()},
              dE=delta[0],dN=delta[1],nfile=b['n_files'],earlier_later=b['ref_delta']))
    with open(D/'visit_updates.csv','w') as f:
        p=csv.DictWriter(f,list(out[0]));p.writeheader();p.writerows(out)
if __name__=='__main__':main()
