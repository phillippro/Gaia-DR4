from reduce import *
from scipy.signal import fftconvolve
data=np.load('cfht.npz')['data'];m=np.average(data[:,0],axis=0,weights=data[:,1]+.0001)
mh=hp(m,5);mh/=np.maximum(.08,np.sqrt(np.maximum(0,smooth(mh**2,250))))
a=np.load('coarse.npz')
def find(i,center=1200,n=384,model=mh):
 p=np.arange(len(a['flux'][i])); y=np.clip(a['flux'][i],150,1500);y=smooth(y,1)-smooth(y,14);y[:350]=0;y[~np.isfinite(y)]=0
 rows=[]
 for sc in np.arange(1.85,3.71,.045):
  u=np.arange(-int(n/2*sc),int(n/2*sc)+1)
  v=np.interp(center+u/sc,p,y);v/=np.linalg.norm(v)+1.e-10
  co=fftconvolve(model,v[::-1],'same')/len(v)**.5
  j=np.argmax(co);rows.append((co[j],sc,grid[j],wave[j],grid[j]-a['u'][i,center]))
 return max(rows)
if __name__=='__main__':
 for i in [14,15,11,8,6,4,3]:
  print(i+1,np.round(find(i),2),np.round(find(i,800),2),flush=True)
