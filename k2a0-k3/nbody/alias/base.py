import os,sys
here=os.getcwd();os.chdir('../six');sys.path.insert(0,os.getcwd())
from model import *
import scipy.linalg as la
import pandas as pd
os.chdir(here)
def state(k,j):
 M=Model(k)
 if os.path.exists('seeds.npz'):x=np.load('seeds.npz')[str(k)+'_'+str(j)].copy()
 else:
  a=np.load('../six/chain%d_%d.npy'%(k,j));a=a[len(a)//2:];x=a[a[:,-1].argmax(),:-1].copy()
 return M,x
def system(k,j):
 M,x=state(k,j);N=M.N;h=M.h/2
 val,ll,norm,plx,fg,fh,R=M.evaluate(x,h=h,detail=True)
 def pred(z):
  s=M.sim(z,h=h);g=M.evaluate(z,h=h,detail=True)[4]
  return np.r_[(s[:n,:,0]@g*ca+s[:n,:,1]@g*sa)*plx,s[n:,0,2]]
 H=X.copy();H[:,2]+=pred(x)[:n]/plx
 W=np.c_[la.block_diag(H,np.ones((len(tr),1)),np.ones((4,1))),approx_derivative(pred,x,method='2-point')]
 e=np.r_[np.hypot(se,np.exp(x[N+2])),np.hypot(er,np.exp(x[N+3])),np.hypot(ea,np.exp(x[N+4]))]
 return np.concatenate(R[:3]),W/e[:,None],e,M.sim(x,h=h),fg,fh
if __name__=='__main__':
 if not os.path.exists('seeds.npz'):np.savez('seeds.npz',**{str(k)+'_'+str(j):state(k,j)[1] for k in [3,22] for j in range(3)})
 for k in [3,22]:
  for j in range(3):
   r,W,e,ss,g,f=system(k,j);print(k,j,state(k,j)[0].score(state(k,j)[1]),np.std(r),g,f,flush=True)
   np.savez('s%d_%d.npz'%(k,j),r=r,W=W,e=e,s=ss,g=g,f=f)
