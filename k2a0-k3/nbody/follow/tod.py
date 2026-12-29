import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.interpolate import CubicSpline
C=299792.458
vis=pd.read_csv('visits.csv',comment='#').sort_values('mjd')
tpl=pd.concat([pd.read_csv('tpl.csv'),pd.read_csv('red.csv',comment='#').head(3)],ignore_index=True)
def high(f):
 z=median_filter(f,17)
 c=gaussian_filter1d(z,30)
 return f/np.maximum(c,1)-1
def data():
 x=C*np.log(10)*(4.179+np.arange(8575)*6e-6)
 keep=np.zeros(len(x),bool)
 for l,h in [(15180,15765),(15900,16395),(16510,16910)]:keep|=(np.exp(x/C)>l)&(np.exp(x/C)<h)
 Y=[]
 for a in vis.itertuples():
  with fits.open(a.file) as h:
   rec=h[11].data[0]
   assert rec[0]==a.apogee_id and rec[6]==a.mjd and rec[3]==172 and int(rec[5])==11823
   y=np.zeros(len(x));mask=keep.copy()
   for j in range(3):
    f,e,b,w,sky,_,tr=[k.data[j,::-1].astype(float) for k in h[1:8]]
    xx=C*np.log(w)-a.vrel
    good=(b==0)&(tr>.94)&(e>0)&(e<f*.02)&(sky<.035*f)&(f>0)
    ii=(x>xx.min())&(x<xx.max())
    y[ii]=CubicSpline(xx,np.nan_to_num(high(f)))(x[ii])
    mask[ii]=np.interp(x[ii],xx,good.astype(float))>.999
   keep&=mask&(abs(y)<.5)
   Y.append(y)
 T={}
 for j in [0,1,2,4,6,7,8]:
  f=fits.getdata(tpl.file[j],1)[0].astype(float)
  z=high(np.nan_to_num(f))
  keep&=(abs(z)<.55)
  T[j]=CubicSpline(x,z)
 return x[keep],np.array(Y)[:,keep],T
def tod(x,Y,T):
 # Positive mixture, optimize normalized correlation over velocities and flux fraction.
 rows=[]; maps=[]
 def cen(y):return y-y.mean(axis=-1,keepdims=True)
 Y=cen(Y);Y/=np.linalg.norm(Y,axis=1)[:,None]
 for p,t in [(0,6),(0,7),(0,8),(1,7),(2,7),(0,4)]:
  a=np.arange(-6,6.01,.25);b=np.arange(-45,45.01,.5)
  U=cen(T[p](x-a[:,None]));V=cen(T[t](x-b[:,None]))
  aa=(U*U).sum(1)[:,None];bb=(V*V).sum(1)[None,:];ab=U@V.T
  for m,y in zip(vis.mjd,Y):
   u=(U@y)[:,None];v=(V@y)[None,:]
   f=np.clip((aa*v-ab*u)/np.maximum(1e-15,(bb*u-ab*v)+(aa*v-ab*u)),0,.5)
   R=((1-f)*u+f*v)/np.sqrt((1-f)**2*aa+f*f*bb+2*f*(1-f)*ab)
   i,j=np.unravel_index(R.argmax(),R.shape)
   rows.append([p,t,m,a[i],b[j],b[j]-a[i],f[i,j],np.max(u/np.sqrt(aa)),R[i,j]])
   if p==0 and t==7:maps.append(R)
 pd.DataFrame(rows,columns='p t mjd dv1 dv2 delta f R1 R2'.split()).to_csv('tod.csv',index=False)
 np.savez('maps.npz',a=a,b=b,R=maps)
if __name__=='__main__':
 X,Y,T=data();print(len(X),np.std(Y,axis=1));tod(X,Y,T)
