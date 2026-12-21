import glob,os,pandas as pd,numpy as np
from astropy.io import fits
from times import *
import concurrent.futures as cf
def measure(v):
 f=str(v.id)+'.fz';u=v.FILTER=='U'
 if not os.path.exists(f):return
 with fits.open(f) as h:
  z=h[1];hdr=z.header;c=hdr['INSTRUME']
  def star(x,y,w):
   x,y=int(round(x)),int(round(y))
   a=z.section[y-w:y+w,x-w:x+w].astype(float)
   Y,X=np.indices(a.shape);B=np.maximum(0,a-np.median(a)-3*np.std(a[:6].clip(0,1000)))
   B*=np.hypot(X-w,Y-w)<w-5
   for k in range(2):
    xx=(B*X).sum()/B.sum();yy=(B*Y).sum()/B.sum();r=np.hypot(X-xx,Y-yy);B*=r<34
   bg=np.median(a[(r>41)&(r<50)])
   return [x-w+xx,y-w+yy,np.max(a[r<35])/hdr['MAXLIN']]+[np.sum(a[r<rad]-bg) for rad in [27,34,40]]
  if u:
   a=z.section[1748:2348,1748:2348];from scipy.ndimage import gaussian_filter
   y,x=np.unravel_index(gaussian_filter(a.reshape(150,4,150,4).mean((1,3)),2).argmax(),(150,150))
   target=star(1748+x*4,1748+y*4,60);off=[(-780,-1320),(-1240,1340)]
  else:
   a=z.section[824:1224,824:1224];from scipy.ndimage import gaussian_filter
   y,x=np.unravel_index(gaussian_filter(a.reshape(100,4,100,4).mean((1,3)),2).argmax(),(100,100))
   target=star(824+x*4,824+y*4,60);off=[(-486,-430),(-202,694)]
  vals=[target]+[star(target[0]+i,target[1]+j,68) for i,j in off]
  return dict(id=v.id,camera=c,airmass=hdr.get('AIRMASS'),**{str(i)+k:a for i,s in enumerate(vals) for k,a in zip(['x','y','sat','a','b','c'],s)})
if __name__=='__main__':
 d=pd.read_csv('u.csv');t=Time(d.DATE_OBS.str.rstrip('Z').values.astype(str),format='isot',scale='utc',location=EarthLocation.from_geodetic(20.81,-32.38,1798))+d.EXPTIME.values/172800
 d['btjd']=(t.tdb+t.light_travel_time(SkyCoord(311.292,-31.343,unit='deg'))).jd-2457000
 d['min']=(d.btjd-3885.5543664526194)*1440
 d=pd.concat([d,pd.read_csv('frames.csv').drop(columns='t')],ignore_index=True)
 old=pd.read_csv('phot.csv') if os.path.exists('phot.csv') else pd.DataFrame(columns=['id'])
 with cf.ThreadPoolExecutor(4) as ex:r=list(ex.map(measure,d[~d.id.isin(old.id)].itertuples()))
 q=d.merge(pd.DataFrame([x for x in r if x],columns=None if any(r) else ['id']))
 p=pd.concat([old,q]).sort_values('btjd');p.to_csv('phot.csv',index=False)
 print(p.groupby('camera')['0sat'].agg(['count','min','max']))
