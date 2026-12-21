from predict import *
from scipy.interpolate import RegularGridInterpolator
x,y,r,pa=sky('2014-08-13');u,v,r2,pa2=sky('2012-08-14')
ix=np.hypot(x-84*np.sin(np.deg2rad(238)),y-84*np.cos(np.deg2rad(238)))<5
print(ix.sum(),q(r2[ix]),q(pa2[ix]),q(mag['K'][ix]))
for yr in [12,14]:
 z=pd.read_csv('map%d.csv'%yr)
 for rd,ang in [(80,250),(74,250),(84,238),(98,267),(72,230),(np.median(r2[ix]),np.median(pa2[ix]))]:
  a=RegularGridInterpolator((np.arange(230,271),np.arange(50,102,2)),z.values[:,2:].reshape(41,26,-1))([[ang,rd]])[0]
  h=a[-8:]*100
  print(yr,round(rd),round(ang),round(100*a[0],3),np.round(h.reshape(2,4).mean(1),2),round(h.std(ddof=1)/np.sqrt(8),2))
