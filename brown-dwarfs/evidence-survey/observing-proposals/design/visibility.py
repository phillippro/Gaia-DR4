"""Geometric and timing screen. No ESO scheduling or promises of night availability."""
from common import *
import warnings,numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation,get_sun,get_body,AltAz
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
iers.conf.auto_max_age=None
iers.conf.iers_degraded_accuracy='ignore'
# The seasons lie past Earth-orientation predictions. A minute timing
# grid is sufficient for design. Regenerate close to the observations.
warnings.filterwarnings('ignore',message='.*polar motions.*')
warnings.filterwarnings('ignore',message='.*dubious year.*')
warnings.filterwarnings('ignore',message='.*UT1.*')
loc=EarthLocation.from_geodetic(-70.404*u.deg,-24.627*u.deg,2635*u.m)
from targets import move
obj={name:SkyCoord(*move(name,2028.15),unit='deg') for name in ['HD','CD']}
def hourang(t,src):return (t.sidereal_time('apparent').hour-src.ra.hour+12)%24-12
def screen(tag,days):
    # Each date refers to the middle of the visit, in UTC.
    z=Time([d+'T00:00:00'for d in days],scale='utc',location=loc)
    # Use 10-minute samples and approximate the solar position for the coarse cut.
    mid=np.arange(-120,671,10) if tag=='HD' else np.arange(-80,601,10)
    src=obj[tag]
    # Coarse analytic cut using sidereal time. Precise topocentric
    # positions at the endpoints are computed below.
    ha=hourang(z,src)[:,None]+mid/60.*1.0027379
    ha=(ha+12.)%24.-12.
    sun=get_sun(z)
    sd=sun.dec.radian[:,None]
    sh=((hourang(z,src)+src.ra.hour-sun.ra.hour)[:,None]+mid/60.)*np.pi/12.
    la=loc.lat.rad
    sinalt=lambda d,h:np.sin(la)*np.sin(d)+np.cos(la)*np.cos(d)*np.cos(h)
    sa=sinalt(sd,sh)
    alt=sinalt(src.dec.rad,ha*np.pi/12.)
    good=(sa<np.sin(-19.*np.pi/180))&(alt>.63)
    full=np.logical_and.reduce([good[:,j:len(mid)-6+j]for j in range(7)])
    costs=np.where(full,np.abs(ha[:,3:-3]),99.)
    k=np.argmin(costs,axis=1)+3
    t=z+mid[k]*u.minute
    tt=t[:,None]+np.arange(-30,31,5)[None,:]*u.minute
    frame=AltAz(obstime=tt,location=loc)
    a=src.transform_to(frame).alt.deg
    sunalt=get_sun(tt).transform_to(frame).alt.deg
    moon=get_body('moon',tt,location=loc)
    sep=src.transform_to(moon.frame).separation(moon).deg
    bj=(t.tdb+t.light_travel_time(src)).jd
    v=src.radial_velocity_correction(obstime=t).to_value(u.km/u.s)
    am=1./np.sin(a.min(1)*np.pi/180.)
    hr=hourang(t,src)
    r=[]
    for i,d in enumerate(days):
        if not full[i,k[i]-3] or am[i]>1.5 or sunalt[i].max()>-18. or sep[i].min()<30:continue
        r.append(dict(target=tag,mid_utc=t[i].isot[:16],start_utc=tt[i,0].isot[:16],end_utc=tt[i,-1].isot[:16],
            bjd_tdb=fmt(bj[i],7),BERV_kms=fmt(v[i],4),HA_h=fmt(hr[i]),max_airmass=fmt(am[i],3),
            min_alt_deg=fmt(min(a[i]),1),max_sun_deg=fmt(max(sunalt[i]),1),min_moon_sep_deg=fmt(min(sep[i]),1)))
    return r
def main():
    out=[]
    for code,year,a,b in [('CD',2027,'09-01','12-31'),('CD',2028,'01-01','04-22'),
            ('CD',2028,'09-01','12-31'),('CD',2029,'01-01','04-22'),
            ('HD',2027,'05-01','08-31'),('HD',2028,'05-01','11-22'),('HD',2029,'05-01','11-22')]:
        q=screen(code,dates(str(year)+'-'+a,str(year)+'-'+b))
        print(code,len(q),q[0]['mid_utc'],q[-1]['mid_utc'],flush=True)
        out.extend(q)
    assert len({(k['target'],k['mid_utc'])for k in out})==len(out)
    save(O/'windows.csv',out)
if __name__=='__main__':main()
