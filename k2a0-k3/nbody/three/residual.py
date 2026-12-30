from fit import *
from pull import ids
import pandas as pd
out=[]
for i,sid in enumerate(ids.split(',')):
 for k in [3,22,31]:
  M=Model(i,k);M.h/=2
  t,a,y,e,p=np.loadtxt(f'al{i}').T;tr,v,er=np.loadtxt(f'rv{i}').T
  phase=t*2*np.pi/ps[i];Z=np.c_[M.A*np.cos(phase)[:,None],M.A*np.sin(phase)[:,None]]
  H=np.stack([f(j*a) for j in range(2,8) for f in (np.sin,np.cos)],axis=1)
  X=np.c_[M.A,M.A*t[:,None]/365,p];L=[]
  for seed in [11,22,33]:
   name=f'{i}_{k}_{seed}'
   d=np.load('b'+name+'.npz');w=np.loadtxt('w'+name)[:,-1]
   for j in np.random.default_rng(seed).choice(len(w),40,p=w):
    x=d['X'][j];q=M.like(x,True);n=M.n
    m,o=M.pars(x);par,ag,ja,jr=q[2*n:2*n+4];fl=q[n:2*n];b=M.out[M.back]
    Y=M.y-par*(M.p+((b[:len(t),:,:2]*fl[None,:,None]).sum(1)*M.A).sum(1))
    def solve(X):
     wt=np.hypot(e,ja);B=np.c_[X,Z]/wt[:,None];c=np.linalg.lstsq(B,Y/wt,rcond=None)[0][-4:];return np.linalg.svd(c.reshape(2,2),compute_uv=False)[0]
    L.append([solve(X),solve(np.c_[X,H])])
  out.append([sid,k,*np.median(L,0)])
pd.DataFrame(out,columns=['source_id','model','residual_mas','residual_extra_scan_mas']).to_csv('residual.csv',index=False)
