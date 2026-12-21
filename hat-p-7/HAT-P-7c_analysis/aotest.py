import glob,numpy as np,pandas as pd
from scipy.ndimage import shift
from predict import *
y,x=np.mgrid[-36:37,-36:37];r=np.hypot(y,x)
def residual(s):
 z=s-s[::-1,::-1]
 return z
def flux(s,dy,dx):
 y0,x0=round(dy),round(dx)
 w=(y-y0)**2+(x-x0)**2<2.6**2
 return residual(s)[w].sum()
rows=[]
for f in sorted(glob.glob('20*.npy')):
 dt=f[:10];band=f[10];x1,y1,rho,pa=sky(dt);rr=np.median(rho)/9.952;theta=np.radians(np.median(pa))
 s=np.median(np.load(f),axis=0);s/=s.max()
 def test(th):
  dy=rr*np.cos(th);dx=-rr*np.sin(th)
  model=shift(s,[dy,dx],order=3)
  return flux(s,dy,dx)/flux(model,dy,dx)
 vals=np.array([test(th) for th in np.arange(36)*np.pi/18]);sig=np.std(vals)
 target=test(theta)
 inj=10**(-.4*np.nanmedian(mag[band]))
 rows.append([dt,f[10:-4],len(np.load(f)),rr*9.952,np.degrees(theta),target,sig,target/sig,-2.5*np.log10(5*sig),inj,inj/sig])
z=pd.DataFrame(rows,columns='date filter n rho PA flux scatter ratio contrast5 expected expected_over_scatter'.split());z.to_csv('ao.csv',index=False);print(z.round(3).to_string(index=False))
