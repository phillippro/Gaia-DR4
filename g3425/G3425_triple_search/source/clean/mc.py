from engine import *
from scipy.stats import beta
import time
lib=ctypes.CDLL('./fast.so')
def ptr(v):return ctypes.c_void_p(v.ctypes.data)
class Search:
 def __init__(self,cf=0):
  self.cf=cf
  a=np.load(f'bank{cf}.npz');self.b=a['rows'];self.x=a['ind'];self.W=a['W'];self.raw=a['raw'];self.F=self.raw.shape[-1]
  self.Z=np.ascontiguousarray(self.b[:,13],dtype='f')
  self.I=np.ascontiguousarray(self.x+np.arange(6)*self.F,dtype='i')
  self.B=self.raw.reshape(nseg,-1).astype('f')
  self.values=self.b[:,11]
  self.k=np.argmax(self.values);self.obs=self.values[self.k]
 def search(self,x):
  assert x.ndim==2 and x.shape[1]==6*self.F and x.shape[0]%64==0, x.shape
  n=len(x);assert n%64==0
  xx=np.ascontiguousarray(x.reshape(n//64,64,-1).transpose(0,2,1),dtype='f');out=np.zeros(n,'f')
  lib.runbank(n,len(self.b),self.F*6,ptr(self.I),ptr(self.Z),ptr(xx),ptr(out))
  return out
 def signs(self,rng,n,group=1):
  gid=np.arange(nseg)//group
  return rng.choice(np.array([-1.,1.],dtype='f'),size=(n,gid.max()+1))[:,gid]
 def contrib(self,ii):
  return self.B[:,self.I[ii]].sum(axis=-1)*self.Z[ii]
def bounds(k,n):return (0 if k==0 else beta.ppf(.05,k,n-k+1),1 if k==n else beta.ppf(.95,k+1,n-k))
def controls(cf):
 rng=np.random.default_rng(11577+cf)
 obj=Search(cf);n=8192
 print(len(obj.b),obj.b[obj.k],np.round(obj.search(np.ones((64,nseg),'f')@obj.B)[0],4),flush=True)
 df=pd.DataFrame(obj.b,columns=['scenario','rotation','P','incl','phase','HI','Jan','Apr5','Apr6','Apr9','Dec','stat','amp','scale','sig'])
 df.nlargest(200,'stat').to_csv('peaks%d.csv'%cf,index=False)
 for group in [1,3]:
  t0=time.time();ctrl=[]
  for j in range(n//512):ctrl.extend(obj.search(obj.signs(rng,512,group)@obj.B))
  ctrl=np.array(ctrl);np.save(f'null{cf}_{group}.npy',ctrl)
  print(cf,group,np.quantile(ctrl,[.1,.5,.95,.99,.999,1]),np.sum(ctrl>=obj.obs),'time',time.time()-t0,flush=True)
if __name__=='__main__':
 controls(0);controls(1)
