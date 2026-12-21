from spec import *
from scipy.ndimage import map_coordinates
import pandas as pd
bjd,bc,ph=np.loadtxt('dates').T
# Doppler shift convention: target(x + dx) matches template(x)
def warp(arm):
 k,x,d0,d1,d2,d3=np.load('cal%d.npy'%arm).T
 u=(x-2000)/2000;v=(k-16)/16
 def mat(u,v):
  return np.array([u**i*v**j for i in range(5) for j in range(3) if i+j<=4]).T
 B=mat(u,v)
 res=[]
 for y in [(d0+d1)/2,d3]:
  ok=np.isfinite(y)
  for _ in range(5):
   coef=np.linalg.lstsq(B[ok],y[ok],rcond=None)[0]
   ok=ok&(abs(y-B@coef)<.045)
  print('scatter pix',arm,ok.sum(),np.std((y-B@coef)[ok]))
  res.append(np.array([mat((np.arange(4080)-2000)/2000,(r-16)/16)@coef for r in range(34 if arm==1 else 32)]))
 return res
def filt(x,sm):
 x=x.astype(float);b=mf(x,5);r=x-b
 xx=np.where(abs(r)>np.median(abs(r))*10,b,x)
 return gf(xx,sm)-gf(xx,23)
def ccshift(f,g,delta,mask):
 # shift in m/s
 shifts=np.arange(-5000,5001,250)
 p=np.arange(4080)
 w=np.where(mask,1,0)
 w[:200]=0;w[-200:]=0;w[1990:2100]=0
 ix=np.where(w)[0]
 if len(ix)<150:return np.nan,0
 a=map_coordinates(f,[(ix[None,:]+shifts[:,None]/delta[ix][None,:])],order=3)
 b=g[ix]
 c=a@b/np.sqrt((a*a).sum(axis=1)*(b@b))
 i=c.argmax()
 if i<1 or i==len(c)-1:return np.nan,0
 return shifts[i]+125*(c[i-1]-c[i+1])/(c[i-1]+c[i+1]-2*c[i]),c[i]
weights=[fits.getheader(x)['ELAPSED'] for x in files[2:]]
def measure(arm):
 a=np.load('arm%d.npy'%arm).astype(float)
 fl=np.load('flat%d.npy'%arm).reshape(3,2,*a.shape[1:]).mean(axis=1)
 wave=l1(arm,'WAVE')[-a.shape[1]:]
 t=l1(arm,'FLUX')[-a.shape[1]:]
 w0,w2=warp(arm)
 rows=[]
 for k in (range(8,30) if arm==1 else range(2,30)):
  w=wave[k];dv=np.gradient(np.log(w))*299792458
  star=(w<5850)|((w>6050)&(w<6270))|((w>6350)&(w<6510))|((w>6585)&(w<6830))|((w>7410)&(w<7550))|((w>7750)&(w<7850))|((w>8400)&(w<8660))
  tell=((w>6865)&(w<6920))|((w>7595)&(w<7690))|((w>7180)&(w<7300))
  for j,z in enumerate([a[0,k],a[1,k],a[2:,k].sum(axis=0)]):
   dx=[w0[k],0,w2[k]][j]
   for sm in [1.5,3]:
    r=filt(z,sm)
    for flat in [0,1]:
     u=fl[j,k];q=filt(u,sm)
     f=r.copy()
     if flat:
      for sl in [slice(160,1980),slice(2110,3900)]:
       f[sl]-=q[sl]*np.dot(q[sl],r[sl])/np.dot(q[sl],q[sl])
     f=map_coordinates(f,[np.arange(4080)+dx],order=3)
     g=filt(t[k],sm)
     for typ,m in [('star',star),('tell',tell)]:
      if m.sum()<150:continue
      rv,c=ccshift(f,g,dv,m)
      rv+=([bc[0],bc[1],np.average(bc[2:],weights=weights)][j]-bc[1]) if typ=="star" else 0
      rows.append([arm,k,j,sm,flat,typ,rv,c])
 return rows
if __name__=='__main__':
 z=pd.DataFrame(measure(1)+measure(3),columns='arm k j sm flat typ rv c'.split());z.to_csv('rvorders.csv',index=False)
 print(z[(z.c>.25)&(z.j!=1)].groupby(['arm','typ','flat','sm','j']).rv.agg(['median','std','count']).round(1))
