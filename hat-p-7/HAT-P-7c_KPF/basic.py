import glob,os,numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
import astropy.units as u
from astropy.utils import iers
iers.conf.auto_download=False
pos=SkyCoord(292.24718,47.96955,unit='deg')
keck=EarthLocation.from_geodetic(-155.47833,19.82833,4160)
def bary(f):
 t=Time(fits.getheader(f)['DATE-MID'],scale='utc',location=keck)
 bjd=(t.tdb+t.light_travel_time(pos)).jd
 return bjd,pos.radial_velocity_correction(obstime=t).value,-np.sin(2*np.pi*(bjd-2454954.35826)/2.20473545)
if __name__=='__main__':
 for f in sorted(glob.glob('spectra/*')):
  print(f,os.stat(f).st_size,bary(f))
 a=fits.open('spectra/maralt.fits')
 print(a['BARY_CORR'].columns.names,a['BARY_CORR'].data[0][:5])
 for f in glob.glob('spectra/*33958*')+glob.glob('spectra/*2023*'):
  a=fits.open(f);print([(x.name,getattr(x,'shape',None)) for x in a][:16])
  print([str(x) for x in a[1].header.cards][:22])
