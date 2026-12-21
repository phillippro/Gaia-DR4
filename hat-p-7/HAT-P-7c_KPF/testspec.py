from meas import *
from scipy.ndimage import map_coordinates
def trial(arm):
 a=np.load('arm%d.npy'%arm).astype(float);wave=l1(arm,'WAVE')[-a.shape[1]:];t=l1(arm,'FLUX')[-a.shape[1]:];w0,w2=warp(arm)
 rows=[]
 for k in range(8,30):
  w=wave[k];dv=np.gradient(np.log(w))*299792458;mask=w<5850
  for j,z in enumerate([a[0,k],a[1,k],a[2:,k].sum(axis=0)]):
   dx=[w0[k],np.zeros_like(w),w2[k]][j]
   g=filt(t[k],1.5)
   f=filt(z,1.5)
   for sig in [0,-200,200]:
    ff=map_coordinates(f,[np.arange(4080)+dx-sig/dv],order=3)
    rv,c=ccshift(ff,g,dv,mask)
    if sig==0:origin=rv
    rows.append([k,j,sig,rv-origin,c])
 return rows
z=pd.DataFrame(trial(1),columns=['order','night','injected','recovered','cc'])
print(z.groupby(['night','injected']).recovered.agg(['median','std']))
z.to_csv('signalcheck.csv',index=False)
