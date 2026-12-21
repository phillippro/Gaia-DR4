from astropy.io import fits
from scipy.ndimage import median_filter,gaussian_filter,shift,map_coordinates
from scipy.optimize import least_squares
import numpy as np,pandas as pd
d=pd.read_csv('survey.csv')
y,x=np.mgrid[-36:37,-36:37];r=np.hypot(y,x);phi=np.arctan2(-x,y)
def cut(row):
 a=fits.getdata('data/'+row.file).astype(float)
 b=median_filter(a[::1,::1],3);a=np.where(abs(a-b)>np.maximum(1000,b*.7),b,a)
 yy,xx=np.unravel_index(gaussian_filter(a,1.7).argmax(),a.shape)
 s=a[y+yy,x+xx]-row.bg
 if s.max()/row.n>10500 or np.argmax(s)==0:return
 s/=s.max();m=r<4
 def fun(q):
  dx,dy,f,h,b=q
  return f*np.exp(-((x[m]-dx)**2+(y[m]-dy)**2)/2/h**2)+b-s[m]
 q=least_squares(fun,[0,0,1,2,0]).x
 if not 1<q[3]<4:return
 return shift(s,[-q[1],-q[0]],order=3)
for (dt,band),g in d.query("it<1 and mode=='position angle'").groupby(['date','band']):
 a=[cut(z) for z in g.itertuples()]
 a=np.array([v for v in a if v is not None]);print(dt,band,len(a),flush=True)
 if len(a)>0:np.save(dt+band,a)
