"""Attach site-specific UT slots to the existing synthetic visit plans."""
from pathlib import Path
import datetime,csv,glob
from astropy import units as u
from astropy.time import Time
from astropy.utils import iers
from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun
iers.conf.auto_download=False;iers.conf.auto_max_age=None
import numpy as np
D=Path(__file__).resolve().parents[1]
def save(name,r):
    with open(D/name,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for a in r for k in a)));w.writeheader();w.writerows(r)
def rows(name):return list(csv.DictReader(open(D/name)))
def run():
    schedule=sum([list(csv.DictReader(open(f))) for f in sorted((D/'tables').glob('forecast_[0-9]*.csv'))],[])
    site={(v['hd'],v['calendar'],v['site']):v for v in rows('inputs/site.csv')}
    coords={r['hd']:(float(r['ra_deg']),float(r['dec_deg'])) for r in rows('inputs/visits.csv')}
    mapping={k:('Maunakea' if k in ('182488','190406') else 'Paranal') for k in coords}
    out=[]
    for key in sorted(mapping):
        k=mapping[key]
        lat,lon,h=(-24.627,-70.404,2635.) if k=='Paranal' else (19.826,-155.478,4160.)
        loc=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,h*u.m)
        use=[q for q in schedule if q['hd']==key]
        g=[site[key,r['calendar'],k] for r in use]
        obj=SkyCoord(*coords[key],unit='deg')
        t=Time([r['mid_utc'] for r in g],format='isot',scale='utc',location=loc)
        bjd=(t.tdb+t.light_travel_time(obj)).mjd
        for offset in [-.5,0.,.5]:
            z=t+offset*u.hour
            horizon=AltAz(obstime=z,location=loc)
            alt=obj.transform_to(horizon).alt.deg
            solar=get_sun(z).transform_to(horizon).alt.deg
            assert np.all((alt>=35.) & (solar<=-18.))
            if offset==0:best=alt.copy();sun=solar.copy()
        for i,r in enumerate(use):
            out.append(dict(**r,**{l:v for l,v in g[i].items() if l not in r},
                   alt_exact=best[i],sun_exact=sun[i],bmjd_tdb=bjd[i]))
    assert len(out)==42
    save('inputs/scheduled.csv',out)
    # Pre-specified imaging times, to avoid using the measured fringe peak for
    # centering a prediction or optimizing a visit.
    names=sorted((D/'gravity').glob('hd206_groups_*.csv'))
    raw=sum([list(csv.DictReader(open(f))) for f in names],[])
    arc=[dict(hd='206893',field=r['name'],mjd=r['epoch'],body=r['body']) for r in raw]
    arc.extend(dict(hd=hd,field=hd+'_'+str(t),mjd=t,body='B') for hd,t in
        [('4747',59802.384),('4747',59804.36666),('4747',60146.341),('72946',60023.1),('984',60991.1)])
    save('inputs/archive_dates.csv',arc)
if __name__=='__main__':run()
