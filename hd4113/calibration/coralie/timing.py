"""Independent clock check of header BJDs using the exposure meter. No data changes."""
import re,csv,json
from pathlib import Path
import numpy as np
from astropy.time import Time
from astropy.coordinates import EarthLocation,SkyCoord
from astropy import units as u
from astropy.utils import iers
from archive_headers import OUT,head
iers.conf.auto_download=False
def decimal(a):
    x=abs(a)
    return np.sign(a)*(x//10000+((x//100)%100)/60+(x%100)/3600)
def run():
    rows=list(csv.DictReader((OUT/'archive.csv').open()))
    key=['MJD-OBS','HIERARCH ESO QC TMMEAN USED','HIERARCH ESO TEL TARG ALPHA','HIERARCH ESO TEL TARG DELTA']
    def cols(r):
        b=head(OUT/'headers'/(r['dp_id']+'.hdr')).decode()
        a={s.split('=')[0].strip():s.split('=')[1].split('/')[0].strip() for s in re.findall('.{80}',b) if '=' in s}
        return [float(a[k]) for k in key]
    mjd,frac,ra,dec=np.asarray([cols(r) for r in rows]).T
    assert np.all((frac>=0)&(frac<=1))
    exps=np.array([float(r['exptime']) for r in rows])
    # Approximate La Silla location. This is a time-system and unit check.
    site=EarthLocation.from_geodetic(-70.735*u.deg,-29.26*u.deg,2400*u.m)
    sky=SkyCoord(ra=15*decimal(ra)*u.deg,dec=decimal(dec)*u.deg,frame='icrs')
    t=Time(mjd,format='mjd',scale='utc',location=site)+exps*frac*u.s
    bjd=(t.tdb+t.light_travel_time(sky,kind='barycentric')).jd
    dt=(np.array([float(x['BJD_TDB']) for x in rows])-bjd)*86400.
    berv=sky.radial_velocity_correction(obstime=t).to_value(u.m/u.s)
    dv=np.array([float(x['berv_kms']) for x in rows])*1000.-berv
    with (OUT/'clock_check.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['product','tmmean_used','delta_bjd_sec','delta_berv_mps'])
        w.writerows(zip([x['dp_id'] for x in rows],frac,dt,dv))
    levels=[0,.025,.16,.50,.84,.975,1]
    q=lambda x:np.quantile(x,levels).tolist()
    info={'levels':levels,'n':len(dt),'delta_bjd_sec':q(dt),'delta_berv_mps':q(dv),
          'tmmean':q(frac),'worst_bjd':rows[np.argmax(abs(dt))]['origin']}
    print(info,flush=True)
    (OUT/'clock_check.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':run()
