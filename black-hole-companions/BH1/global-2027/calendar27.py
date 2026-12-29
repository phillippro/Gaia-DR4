import numpy as np,pandas as pd
from astropy.time import Time
from astropy import units as u
from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun,get_body
from astropy.utils import iers
iers.conf.auto_download=False
site=EarthLocation.from_geodetic(-70.404*u.deg,-24.627*u.deg,2635*u.m)
star=SkyCoord(262.1712,-.5811,unit='deg')
t=Time('2027-02-01',location=site)+np.arange(0,258*24*2,1)*.5*u.hour
def alt(t):
 f=AltAz(obstime=t,location=site)
 return star.transform_to(f).alt.deg,get_sun(t).transform_to(f).alt.deg
a,s=alt(t);ok=(a>36)&(s< -19);t=t[ok];a=a[ok];s=s[ok]
moon=get_body('moon',t,site).transform_to(AltAz(obstime=t,location=site))
sep=moon.separation(star.transform_to(AltAz(obstime=t,location=site))).deg
x=pd.DataFrame(dict(utc=t.isot,night=(t-12*u.h).isot.astype(str),bjd=t.tdb.jd+t.light_travel_time(star).to_value(u.day),alt=a,sun=s,moon=sep))
x['night']=x.night.str[:10];x=x[x.moon>35];x.to_csv('allslots.csv',index=False)
L=[]
for j,(_,g) in enumerate(x.groupby('night')):
 if j%3:continue
 for k in sorted(set([0,len(g)//2,len(g)-1])):L.append(g.iloc[k])
y=pd.DataFrame(L);print(len(y),y.night.nunique(),y.iloc[[0,-1]])
y.to_csv('slots.csv',index=False)
