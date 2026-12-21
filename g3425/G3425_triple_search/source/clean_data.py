from engine import *
from numpy.linalg import qr
from astropy.coordinates import SkyCoord,EarthLocation,get_body,get_sun,AltAz
from astropy.time import Time
from astropy.utils import iers
from astropy import units as un
iers.conf.auto_download=False
loc=EarthLocation.from_geodetic(-155.47,19.826,4180)
tm=Time(np.r_[np.load('hires.npz')['time'],np.load('cfht.npz')['dates']],format='mjd',scale='utc',location=loc)
tg=SkyCoord(94.2787658,23.7302172,unit='deg')
moon=get_body('moon',tm);sun=get_sun(tm)
bc=tg.radial_velocity_correction(obstime=tm).to_value(un.km/un.s)
frame=AltAz(obstime=tm,location=loc)
ma=moon.transform_to(frame).alt.deg
sa=sun.transform_to(frame).alt.deg
sep=moon.transform_to(frame).separation(tg.transform_to(frame)).deg
illum=(1-np.cos(moon.transform_to(frame).separation(sun.transform_to(frame)).rad))/2
obs=np.array([np.nan,10.83,11.59,11.43,11.38,-23.79])
sky=bc-obs
s=gaussian_filter1d(sample_temp('5800_4.50_-0.0.npz'),6.0)
# check the sky reference against a free-velocity solar-template search
vgrid=np.arange(-140,141)
S=project(s[idx[:,None,:]-vgrid[None,:,None]])
W=weights(False);wd=W[bands]
D=(wd@Y)@S.transpose(0,2,1)
sums=D.sum(axis=0)
norm=np.einsum('bee,bvx,bvx->ev',wd,S,S,optimize=True)
ratio=sums/norm
m=sums/norm**.5
df=pd.DataFrame(dict(utc=tm.isot,BERV=bc,giant=obs,sky=sky,moon_alt=ma,moon_dist=sep,moon_illum=illum,sun_alt=sa,peak=vgrid[np.argmax(m,axis=1)],scale=ratio[np.arange(6),np.argmax(m,axis=1)],solar_amp=[ratio[k,abs(vgrid-vel).argmin()] for k,vel in enumerate(sky)]))
print(df.round(3).to_string(index=False));df.to_csv('sky.csv',index=False)
np.savez('solar.npz',v=vgrid,m=m,amp=ratio,dot=D,norm=norm)
# eliminate two solar-line patterns and velocity derivatives, identically from observations and all trial spectra
QQ=[Q]
for v in (-41,33):
 xx=s[idx-v]
 QQ.append(np.stack([xx,np.gradient(xx,axis=1)],axis=2))
qq=np.linalg.qr(np.concatenate(QQ,axis=2))[0]
R=Y-(Y@qq)@qq.transpose(0,2,1)
d=dict(a);d['Q']=qq;d['R']=R
Path('clean').mkdir(exist_ok=True)
np.savez_compressed('clean/blocks.npz',**d)
