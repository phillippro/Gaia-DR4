"""Only public CRIRES catalogue times and exposure lengths for forward predictions."""
from disjoint import D,save,np
import csv,datetime
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
iers.conf.auto_download=False;iers.conf.auto_max_age=None
from collections import defaultdict
def main():
    g=defaultdict(list)
    for r in csv.DictReader(open(D/'raw_inventory.csv')):
        if r['target']!='CD-35 2722B' or float(r['exposure'])<500.:continue
        g[r['dp_id'][6:16]].append(r)
    with np.load(D/'astro'/'cd_astrometry.npz') as f:pos=f['coord'][1]
    obj=SkyCoord(*pos,unit='deg')
    loc=EarthLocation.from_geodetic(-70.404*u.deg,-24.627*u.deg,2635.*u.m)
    pub=np.loadtxt(D/'published.dat')[:,0];out=[]
    for day,obs in sorted(g.items()):
        assert len(obs)==2
        mid=np.mean([float(r['mjd_obs'])+float(r['exposure'])/172800. for r in obs])
        t=Time(mid,scale='utc',format='mjd',location=loc)
        b=(t.tdb+t.light_travel_time(obj)).jd
        distance=min(abs(b-pub))
        use=day>='2026-03-01' and distance>7
        label='future' if use else ('published' if distance<.1 else 'same_ob_as_published')
        out.append(dict(day=day,mean_utc=t.isot,bjd=b,offset_d=distance,role=label,berv=obj.radial_velocity_correction(obstime=t).to_value(u.km/u.s),
                program=obs[0]['prog_id'],ob=obs[0]['ob_id'],release_both=max(z['release_date'] for z in obs),dp_ids='|'.join(z['dp_id'] for z in obs)))
    assert sum(r['role']=='future' for r in out)==6
    save('future_spectra.csv',out)
if __name__=='__main__':main()

