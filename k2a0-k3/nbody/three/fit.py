import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,ctypes as ct,sys,time
from scipy.special import expit,ndtr,logsumexp
arr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
fn=ct.CDLL('./tree.so').solve
fn.argtypes=[ct.c_int,arr,arr,arr,ct.c_int,arr,ct.c_double,ct.c_double]
grid=np.loadtxt('grid').T
pl=[9.025,7.035,4.61];ps=[20.63895,10.21066,27.45779]
class Model:
 def __init__(self,i,k):
  self.i=i;self.k=k;self.n=n=3 if k==3 else 4;self.dim=2*n+5+6*(n-1)
  t,a,y,e,p=np.loadtxt('al%d'%i).T;u,v,w=np.loadtxt('rv%d'%i).T
  self.P=np.loadtxt('p%d'%i);self.sed=np.loadtxt('sed%d'%i)
  self.h=(ps[i] if n==4 else self.P[1,0])/23
  self.ts=np.sort(np.r_[t,u]);self.back=np.argsort(np.argsort(np.r_[t,u]));self.out=np.empty((len(self.ts),n,3))
  H=np.stack([f(k*a) for k in range(2,8) for f in [np.sin,np.cos]],axis=1)
  C=np.loadtxt('corr%d'%i);self.y=y-H@C[0];self.v=v;self.w=w*w
  self.A=np.c_[np.cos(a),np.sin(a)];self.p=p
  X=np.c_[self.A,self.A*t[:,None]/365]
  Q=np.linalg.qr(X,mode='complete')[0][:,4:]
  self.E,B=np.linalg.eigh(Q.T@(np.diag(e*e)+H@C[1:]@H.T)@Q)
  self.U=B.T@Q.T
  self.m0=np.array([[.51,.16,.135],[.76,.25,.235],[1.26,.36,.75]][i]+([.065] if n==4 else []))
  if k==31:self.m0[[1,3]]=self.m0[[3,1]]
 def pars(self,x):
  i=self.i;n=self.n
  m=self.m0*np.exp(x[:n]*np.array([.22 if j==0 else .95 if self.m0[j]==.065 else .45 for j in range(n)]))
  o=self.P.copy();z=x[2*n+5:].reshape(-1,6)
  o[:,0]*=np.exp(z[:2,0]*[.055,.006])
  o[:,1]=expit(np.log(o[:,1]/(1-o[:,1]))+z[:2,1]*.6)
  o[:,2:]+=z[:2,2:]*[.35,.24,.45,.28]
  if n==4:
   r=z[2];b=2*np.pi*ndtr(r[4])
   o=np.vstack((o,[ps[i]*np.exp(.4*ps[i]/1730*r[0]),.65*ndtr(r[1]),2*np.pi*ndtr(r[2]),np.arccos(2*ndtr(r[3])-1),b,b+2*np.pi*ndtr(r[5])]))
   if self.k==31:o=o[[0,2,1]].copy()
  return m,o
 def like(self,x,detail=False):
  n=self.n;i=self.i;m,o=self.pars(x)
  if max(m)>2.65 or fn(self.k,m,o,self.ts,len(self.ts),self.out,self.h,0.):return -1e50
  a,b,c,d,f=x[2*n:2*n+5];par=pl[i]*np.exp(.03*a);ag=self.sed[6]*np.exp(.45*b)
  ja=[.18,.07,.06][i]*np.exp(.7*c);jr=[4,1.5,2][i]*np.exp(.9*d)
  g=np.array([np.interp(m,grid[0],h) for h in grid[1:]])
  shift=x[n:2*n]*.42;shift[0]+=[0,0,-.7][i]
  F=10**(-.4*(g[1:]+shift))*np.minimum(m/.078,1)**3
  tot=F.sum(1);fl=F[0]/tot[0]
  sed=-2.5*np.log10(tot)+10-5*np.log10(par)+ag*np.array([1,1.28,.76,.33,.12])
  ch=np.sum(((sed-self.sed[:5])/[.14,.21,.16,.17,.23])**2)+((g[0]@fl-self.sed[5])/280)**2
  t=len(self.y);z=self.out[self.back]
  Y=self.y-par*(self.p+((z[:t,:,:2]*fl[None,:,None]).sum(1)*self.A).sum(1))
  W=1/(self.E+ja*ja);r=self.U@Y
  rvwt=expit(f-1.7)*F[2]/tot[2];rvwt[0]+=1-rvwt.sum()
  V=self.v-z[t:,:,2]@rvwt;w=1/(self.w+jr*jr);V-=V@w/w.sum()
  if detail:return np.r_[m,fl,par,ag,ja,jr,np.std(r),np.std(V),ch,o.ravel()]
  return -.5*(ch+(r*r)@W-np.log(W).sum()+(V*V)@w-np.log(w).sum()+np.log(w.sum()))
def run(i,k,seed,N=160,moves=6):
 M=Model(i,k);D=M.dim;rng=np.random.default_rng(seed);R=rng.normal
 X=R(size=(N,D));L=np.array(list(map(M.like,X)));beta=Z=0;trace=[];start=time.time()
 name=f'b{i}_{k}_{seed}'
 while beta<1:
  lo=beta;hi=1
  for j in range(42):
   mid=(lo+hi)/2;v=(mid-beta)*L;u=np.exp(v-logsumexp(v))
   if u@u>1/(.72*N):hi=mid
   else:lo=mid
  if mid>.999999999:mid=1
  v=(mid-beta)*L;Z+=logsumexp(v)-np.log(N);beta=mid
  A=np.searchsorted(np.cumsum(u),(np.arange(N)+rng.random())/N);X=X[A];L=L[A]
  B=np.linalg.cholesky(np.cov(X.T)+np.eye(D)*.0002);acc=0
  for j in range(moves):
   Y=X+R(size=X.shape)@B.T*(2.15/np.sqrt(D))
   if j%3==2:
    q=rng.integers(D,size=N);Y=X.copy();Y[np.arange(N),q]+=R(size=N)*.35
   U=np.array(list(map(M.like,Y)))
   yes=(U-L)*beta-.5*(Y*Y-X*X).sum(1)>np.log(rng.random(N))
   X[yes]=Y[yes];L[yes]=U[yes];acc+=yes.mean()
  trace.append([beta,Z,L.max(),acc/moves,time.time()-start]);print(len(trace),*np.round(trace[-1],5),flush=True)
  if len(trace)>120:raise RuntimeError()
 np.savez(name,X=X,L=L,trace=trace,values=[M.like(x,True) for x in X])
if __name__=='__main__':run(*map(int,sys.argv[1:]))
