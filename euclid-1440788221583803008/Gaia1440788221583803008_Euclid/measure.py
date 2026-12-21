import pandas as pd,numpy as np,glob
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.optimize import least_squares
refs=pd.read_csv('refs.csv');g=pd.read_csv('epoch').iloc[0]
def cen(z,x,y,rad):
 i,j=round(x),round(y);v=z[j-10:j+11,i-10:i+11].astype(float)
 if v.shape!=(21,21):return [np.nan]*2
 v-=np.nanmedian(v);Y,X=np.mgrid[-10:11,-10:11]
 if np.nanmax(v[8:13,8:13])<80:return [np.nan]*2
 a,b=x-i,y-j
 for rr in [0,rad,rad]:
  r=np.hypot(X-a,Y-b);k=(r<7)&(r>=rr)&(v<30000)&np.isfinite(v)
  if k.sum()<30:return [np.nan]*2
  def fun(p):
   u,w,l,h=p
   return (np.exp(l)*(1+((X[k]-u)**2+(Y[k]-w)**2)/np.exp(h))**-2-v[k])/np.sqrt(25+np.maximum(v[k],0))
  p=least_squares(fun,[a,b,np.log(max(100,np.nanmax(v))),0],loss='soft_l1',f_scale=3,max_nfev=60).x
  a,b=p[:2]
 return i+a,j+b
def measure(file):
 h=fits.open(file)[0];w=WCS(h.header);z=h.data
 mjd=int(file.split('_')[-1].split('.')[0])/1000;t=(mjd-51544.5)/365.25-17.5
 a,d=np.deg2rad([g.ra0,g.dec0]);X,Y,Z=get_body_barycentric('earth',Time(mjd,format='mjd')).xyz.value*1.01
 px=X*np.sin(a)-Y*np.cos(a);py=(X*np.cos(a)+Y*np.sin(a))*np.sin(d)-Z*np.cos(d)
 q=refs.query("astrometry_origin=='all_source_astrometry' and pmra_error<0.5 and phot_g_mean_mag>16").copy()
 ra=np.r_[g.ra0,q.ra];de=np.r_[g.dec0,q.dec];pl=np.r_[0,q.parallax]
 R=ra+(np.r_[-180,q.pmra]*t+pl*px)/3.6e6/np.cos(np.deg2rad(de));D=de+(np.r_[-153,q.pmdec]*t+pl*py)/3.6e6
 xy=w.all_world2pix(np.c_[R,D],0);k=np.all((xy>12)&(xy<2035),axis=1)
 if not k[0]:return
 def offsets(rad):
  c=np.array([cen(z,x,y,rad if i==0 else 0) for i,(x,y) in enumerate(xy) if k[i]])
  off=(w.all_pix2world(c,0)-np.c_[R,D][k])*[np.cos(d)*3.6e6,3.6e6]
  return off
 o=offsets(0);rr=o[1:];rr=rr[np.linalg.norm(rr,axis=1)<60]
 ref=np.median(rr,axis=0);sc=np.std(rr,axis=0)
 vals=[o[0]-ref]
 for rad in [2,3,4]:
  c=cen(z,*xy[0],rad);vals.append((w.all_pix2world([c],0)[0]-[R[0],D[0]])*[np.cos(d)*3.6e6,3.6e6]-ref)
 print(file,xy[0],len(rr),ref,sc,np.round(vals,2),flush=True)
 return [t,px,py,len(rr),*ref,*sc,*np.ravel(vals)]
if __name__=='__main__':
 rows=[measure(f) for f in sorted(glob.glob('im*.fits'))];np.savetxt('positions.txt',[r for r in rows if r is not None])
