from analysis import *
import matplotlib.pyplot as plt
from scipy.linalg import lstsq
grid=np.arange(400,1601,5)
def solve(T,H,P,C,Y,harm=True):
 S,D=np.sin(H),np.cos(H)
 X=np.c_[S,D,P,T*S,T*D,C,S*T*T,D*T*T]
 if harm:X=np.c_[X,np.sin(3*H),np.cos(3*H)]
 def design(period):
  M=2*np.pi*T[None,:]*365.25/period+np.arange(180)[:,None]*np.pi/90
  E=M.copy()
  for _ in range(12):E-=(E-.74*np.sin(E)-M)/(1-.74*np.cos(E))
  x=np.cos(E)-.74;z=np.sqrt(1-.74**2)*np.sin(E)
  return np.stack([S*x,S*z,D*x,D*z],axis=2)
 def test(train,valid,scan=False):
  A=X[train];B=Y[train];pin=np.linalg.pinv(A)
  R=B-A@pin@B
  def trial(per):
   U=design(per);V=U[:,train];K=V-A@(pin@V)
   b=np.linalg.pinv(K)@R
   rss=np.mean((R-K@b)**2,axis=1)
   ix=np.argmin(rss,axis=0)
   if scan and per!=963:return np.sqrt(rss[ix,np.arange(Y.shape[1])])
   pred=np.column_stack([(U[i,valid]-X[valid]@pin@V[i])@b[i,:,k] for k,i in enumerate(ix)])
   return pred
  base=Y[valid]-X[valid]@pin@B
  return base,base-trial(963),np.array([trial(per) for per in grid]) if scan else None
 allrows=np.ones(len(T),bool)
 r0,r1,periods=test(allrows,allrows,True)
 blocks=np.cumsum(np.r_[True,np.diff(T)*365.25>4])
 cv0=[];cv1=[]
 for b in np.unique(blocks):
  a,z,_=test(blocks!=b,blocks==b);cv0.append(a);cv1.append(z)
 rms=lambda v:np.sqrt(np.mean(np.vstack(v)**2,axis=0))
 a,b=rms(r0),rms(r1)
 print('groups',max(blocks),'rms0 rms1 cv0 cv1 bestP fraction')
 print(np.c_[a,b,rms(cv0),rms(cv1),grid[np.argmin(periods,axis=0)],np.mean(periods<=b,axis=0)].round(4))
 return periods,r0,r1
