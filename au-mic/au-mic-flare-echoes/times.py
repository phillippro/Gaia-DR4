from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
iers.conf.auto_download=False
def bt(df):
 t=Time(df.DATE_OBS.str.rstrip('Z').values.astype(str),format='isot',scale='utc',location=EarthLocation.from_geodetic(-156.257,20.707,3055))+df.EXPTIME.values/172800
 return (t.tdb+t.light_travel_time(SkyCoord(311.292,-31.343,unit='deg'))).jd-2457000
T0=3883.9444083506464
