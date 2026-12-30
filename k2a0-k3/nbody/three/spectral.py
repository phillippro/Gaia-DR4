from fit import *
from scipy.ndimage import gaussian_filter1d
from pathlib import Path
import pandas as pd
def kernel(i):
 d=np.load(f'ep{i}.npz');f=np.loadtxt(f'spec{i}')[:,0];w=846+np.arange(961)*.025
 m=gaussian_filter1d(np.nan_to_num(f,nan=1),1.1)
 rv=np.loadtxt(f'rv{i}')[:,1];Y=d['y'];E=d['e']
 gridv=np.arange(-250,251,1.)
 K=[];data=[]
 for y,e,v in zip(Y,E,rv):
  use=np.isfinite(y+e)&(e>0)&(e<2)&(w>847)&(w<869)
  B=np.stack([np.interp(w[use]/(1+(v+dv)/299792.458),w,m)-1 for dv in gridv])
  sig=np.hypot(e[use],.018)
  X=np.stack([np.ones(use.sum()),w[use]-858,B[250],B[251]-B[249]]).T/sig[:,None]
  Q=np.linalg.qr(X)[0]
  r=(gaussian_filter1d(B[250],2)-B[250])/sig;r-=Q@(Q.T@r);r/=np.linalg.norm(r)
  data.append(r@((y[use]-1)/sig));K.append((B/sig)@r)
 K=np.array(K);data=np.array(data);np.savetxt(f'width{i}',np.c_[rv,data])
 def score(M,x):
  n=M.n;m,o=M.pars(x);z=M.out[M.back][-len(rv):,:,2]
  off=x[n:2*n]*.42;off[0]+=[0,0,-.7][i]
  F=10**(-.4*(np.interp(m,grid[0],grid[4])+off))*np.minimum(m/.078,1)**3
  wt=expit(x[2*n+4]-1.7)*F/F.sum();wt[0]+=1-wt.sum()
  q=np.clip(z-(z@wt)[:,None]+250,0,499.999);j=q.astype(int);r=q-j
  b=np.arange(len(rv))[:,None];h=((1-r)*K[b,j]+r*K[b,j+1])@wt
  h-=h.mean()
  return (data@h-.5*h@h)/max(1,np.var(data))
 return score
def update(i,k,s):
 name=f'b{i}_{k}_{s}'
 while not Path(name+'.npz').exists():time.sleep(2)
 time.sleep(.3)
 d=np.load(name+'.npz');M=Model(i,k);score=kernel(i);a=[]
 for x,L in zip(d['X'],d['L']):
  M.h=(ps[i] if k!=3 else M.P[1,0])/46
  L2=M.like(x)
  a.append([L2-L,score(M,x) if L2>-1e40 else 0])
 a=np.array(a);q=a.sum(1);w=np.exp(q-logsumexp(q))
 np.savetxt('w'+name[1:],np.c_[a,w])
 z=d['trace'][-1,1];print(i,k,s,z,z+logsumexp(q)-np.log(len(q)),1/(w@w),np.median(abs(a[:,0])),np.median(a[:,1]),flush=True)
if __name__=='__main__':
 from multiprocessing import Pool
 with Pool(3) as p:p.starmap(update,[(i,k,s) for s in (11,22,33) for k in (3,22,31) for i in (0,2,1)],chunksize=1)
