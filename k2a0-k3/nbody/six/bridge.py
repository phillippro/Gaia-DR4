from model import *
from scipy.special import expit
from scipy.optimize import brentq
from multiprocessing import Pool
# logistic transform for bounded coordinates. Centre branch cuts on circular mean
def estimate(job):
 k,j,seed=job;M=Model(k);rng=np.random.default_rng(185+j*36+seed+1560*k)
 f='chain%d_%d.npy'%(k,j)
 a=np.load(f);a=a[len(a)//2:];d=a.shape[1]-1
 r=M.hi-M.lo;ang=M.angles
 offset=np.zeros(d)
 offset[ang]=np.angle(np.exp(1j*a[:,ang]).mean(0))-(M.hi[ang]+M.lo[ang])/2
 p=(a[:,:-1]-M.lo-offset)/r;p[:,ang]%=1.
 p=np.clip(p,1e-12,1-1.e-12)
 z=np.log(p/(1-p))
 train=(np.arange(len(a))//100)%2==seed
 mu=z[train].mean(0);C=np.cov(z[train].T);L=np.linalg.cholesky(C+np.diag(1.e-8*np.diag(C)))
 def ratio(z,p,lp):
  g=-.5*np.sum(np.linalg.solve(L,(z-mu).T)**2,axis=0)-np.log(np.diag(L)).sum()-.5*d*np.log(2*pi)
  return lp+np.log(p*(1-p)*r).sum(1)-g
 R=ratio(z[~train],p[~train],a[~train,-1])
 Z=mu+rng.normal(size=(320,d))@L.T
 P=expit(Z)
 q=np.array([M.score(M.wrap(x)) for x in P*r+M.lo+offset])
 U=ratio(Z,P,q)
 # equal bridge mixture coefficients
 if not np.isfinite(U).any():return
 def balance(lz):return expit(U-lz).mean()-expit(lz-R).mean()
 root=brentq(balance,-1.e6,1.e6)
 wa=expit(U-root);wb=expit(root-R)
 print(k,j,seed,round(root,4),round(wa.sum()**2/(wa@wa),2),round(wb.sum()**2/(wb@wb),2),round(wa.mean(),6),flush=True)
if __name__=='__main__':
 jobs=[(k,j,s) for k in modes for j in range(4 if modes[k]>=5 else 3) for s in [0,1]]
 import time
 def ready(job):
  k,j,s=job
  try:return len(np.load('chain%d_%d.npy'%(k,j)))>=(10000 if k==3 else 6000)
  except (ValueError,OSError):return False
 with Pool(3) as pool:
  while jobs:
   todo=[j for j in jobs if ready(j)]
   if not todo:time.sleep(4);continue
   pool.map(estimate,todo,chunksize=1)
   jobs=[j for j in jobs if j not in todo]
