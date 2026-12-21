from meas import *
from scipy.interpolate import CubicSpline
def cross(a,b):
 # apodization
 a=a-a.mean();b=b-b.mean()
 w=np.hanning(len(a))**.22
 d=correlate(a*w,b*w,'full')/np.linalg.norm(a*w)/np.linalg.norm(b*w)
 j=len(a)-1;ix=j+np.arange(-8,9);s=CubicSpline(np.arange(-8,9),d[ix])
 grid=np.linspace(-5,5,2001);r=grid[np.argmax(s(grid))]
 return r*875,s(r)
def measure2(arm):
 a=np.load('arm%d.npy'%arm).astype(float);fl=np.load('flat%d.npy'%arm).reshape(3,2,*a.shape[1:]).mean(axis=1)
 wave=l1(arm,'WAVE')[-a.shape[1]:];w0,w2=warp(arm);rows=[]
 for k in (range(8,30) if arm==1 else range(2,30)):
  w=wave[k];vel=299792458*np.log(w[0]/w)
  intervals=[(4480,5850),(6050,6270),(6350,6510),(6585,6830),(7410,7550),(7750,7850),(8400,8660),(6865,6920),(7595,7690)]
  for low,high in intervals:
   tel=low in [6865,7595]
   for l,r in [(220,1980),(2110,3850)]:
    ix=np.where((w>low)&(w<high)&(np.arange(4080)>=l)&(np.arange(4080)<r))[0]
    if len(ix)<500:continue
    q=np.arange(vel[ix[0]],vel[ix[-1]],875)
    for sm in [1.5,3.]:
     for flat in [0,1]:
      fs=[]
      for j,z in enumerate([a[0,k],a[1,k],a[2:,k].sum(axis=0)]):
       dx=[w0[k],np.zeros_like(w),w2[k]][j]
       f=filt(z,sm)
       if flat:
        u=filt(fl[j,k],sm)
        f-=u*np.dot(u[ix],f[ix])/np.dot(u[ix],u[ix])
       corr=0 if tel else ([bc[0],bc[1],np.average(bc[2:],weights=weights)][j]-bc[1])
       pix=np.interp(q+corr,vel,np.arange(4080)+dx)
       fs.append(map_coordinates(f,[pix],order=3))
      for j,jj in [(0,1),(2,1),(0,2)]:
       v,c=cross(fs[j],fs[jj]);rows.append([arm,k,l,j,jj,sm,flat,'tel' if tel else 'star',-v,c])
 return rows
if __name__=='__main__':
 z=pd.DataFrame(measure2(1)+measure2(3),columns='arm k l j jj sm flat typ rv c'.split())
 z.to_csv('paired.csv',index=False)
