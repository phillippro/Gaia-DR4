import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import ctypes as ct,numpy as np,sys,time
from scipy.optimize import least_squares
from scipy.optimize._numdiff import approx_derivative
from scipy.special import logsumexp
ar=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
fn=ct.CDLL('./tree.so').solve
fn.argtypes=[ct.c_int,ar,ar,ar,ct.c_int,ar,ct.c_double,ct.c_double]
t,ang,y,se,par=np.loadtxt('al.dat').T
tr,rv,er=np.loadtxt('rv.dat').T
ta,ra,ea=np.loadtxt('apogee.csv',skiprows=1,delimiter=',',usecols=(4,2,3)).T
n=len(t);times=np.r_[t,tr,ta];ix=np.argsort(times);back=ix.argsort();ts=times[ix]
sa,ca=np.sin(ang),np.cos(ang)
X=np.array([sa,ca,par,sa*t/365.25,ca*t/365.25,np.sin(3*ang),np.cos(3*ang),np.sin(5*ang),np.cos(5*ang)]).T
D=dict(np.load('data.npz'));grid=D['grid'];A=D['ext'];obs=D['obs']
cov=np.diag(np.array([.01,.01,.01,.026,.021,.023,.031,.021])**2+np.array([.065,.035,.04,.045,.045,.04,.08,.115])**2)+.15**2+.1**2*np.outer(A,A)
L=np.linalg.inv(np.linalg.cholesky(cov))
modes={3:3,22:4,31:4,32:5,23:5,33:6}
steps={3:1.,22:.82,31:.16,32:.14,23:.22,33:.13}
pi=np.pi
class Model:
 def __init__(self,k):
  self.k=k;N=self.N=modes[k];self.h=steps[k]
  # order: masses, two component magnitude offsets, ln jitter, orbits P e M i w L
  lo=[.4,.09,.08]+[-7.6]*(N-3)+[-1.6,-1.6,-4.6,-3.5,-3.7]
  hi=[.88,.48,.48]+[np.log(.2)]*(N-3)+[1.6,1.6,-1.,1.,.5]
  for j in range(N-1):
   lo+=[[680,23.8,39,3.86,2.30][j],.001,0.,.001,-pi,-pi]
   hi+=[[750,24.35,44,3.93,2.39][j],[.5,.55,.82,.45,.45][j],2*pi,pi-.001,pi,pi]
  self.lo=np.array(lo);self.hi=np.array(hi)
  self.O=N+5;self.ii=np.arange(self.O+3,len(lo),6)
  self.angles=np.r_[self.ii-1,self.ii+1,self.ii+2]
  self.const=-np.log(self.hi-self.lo).sum()+(N-1)*np.log((pi-.002)/(2*np.cos(.001)))+2*np.log(3.2/(.4*np.sqrt(2*pi)*.9999366575))
 def wrap(self,x):
  a=self.angles;x[a]=(x[a]-self.lo[a])%(2*pi)+self.lo[a];return x
 def masses(self,x):
  m=x[:self.N].copy();m[3:]=np.exp(m[3:]);return m
 def sim(self,x,h=None,years=0.):
  m=self.masses(x);p=x[self.O:].copy()
  out=np.zeros((len(ts),self.N,3)) if not years else np.zeros(3)
  flag=fn(self.k,m,p,ts,len(ts),out,h or self.h,years)
  if years:return flag,*out
  if flag:return None
  return out[back]
 def evaluate(self,x,fit=False,detail=False,h=None):
  N=self.N;m=self.masses(x)
  s=self.sim(x,h)
  if s is None:return None
  mags=np.array([np.interp(m,grid[:,0],c) for c in grid[:,2:].T])
  mags[:,1:3]+=x[N:N+2]
  flux=10**(-.4*mags)*np.minimum(1,m/.079)**6
  total=flux.sum(1);fg,fh=(flux/total[:,None])[[1,4]]
  sky=s[:n,:,0]@fg*ca+s[:n,:,1]@fg*sa
  jit=np.exp(x[N+2:N+5]) if not fit else np.array([.07,.55,.17])
  e=np.hypot(se,jit[0]);H=X.copy();H[:,2]+=sky
  B=H/e[:,None];G=B.T@B;b=np.linalg.solve(G,B.T@(y/e))
  z=(y-H@b)/e
  norm=np.log(e).sum()+.5*np.linalg.slogdet(G)[1]
  R=[z]
  for a,err,v,j in [(rv,er,s[n:-4,0,2],jit[1]),(ra,ea,s[-4:,0,2],jit[2])]:
   u=np.hypot(err,j);w=u**-2
   r=a-v;R.append((r-r@w/w.sum())/u)
   norm+=np.log(u).sum()+.5*np.log(w.sum())
  if b[2]<=0:return None
  R.append(L@(-2.5*np.log10(total)+5*np.log10(100/b[2])+.04*A-obs))
  # relative line motions after projection out of depth, centroid and width
  dv=np.clip(s[-4:,1:,2]-s[-4:,0:1,2],-179.99,179.99)+180
  i=dv.astype(int);f=(dv-i)[:,:,None];tpl=D['tpl']
  pred=(tpl[i]*(1-f)+tpl[i+1]*f).transpose(0,2,1)@fh[1:]
  R.append(((pred-pred.mean(0)-D['spec'])/.035).ravel())
  R.append(x[N:N+2]/.4)
  if fit:return np.concatenate(R)
  ll=-.5*np.array([r@r for r in R])
  val=ll.sum()-norm+self.const+np.log(np.sin(x[self.ii])).sum()
  if detail:return val,ll,norm,b[2],fg,fh,R
  return val
 def score(self,x):
  if np.any(x<=self.lo) or np.any(x>=self.hi):return -np.inf
  v=self.evaluate(x)
  return v if v is not None and np.isfinite(v) else -np.inf
 def start(self,seed):
  N=self.N;k=self.k
  x=[.587,.185,.181]+([np.log(.0012 if k==31 else .055)] if N>=4 else [])+([np.log(.003 if k==32 or k==33 else .001)] if N>=5 else [])+([np.log(.0008)] if N==6 else [])
  x+=[.0,.15,-2.6,-.45,-2.0,712,.26,3.1,.13,2.48,.69,24.062,.19,.81,.23,.38,3.24]
  if N>=4:x+=([41.63,.18,1.,3.035,-.18,2.55] if k==31 else [41.26,.29,4.3,.38,-.6,2.6])
  if N>=5:x+=[3.896,.07,1.1+seed*1.7,.6+.3*seed,.6,.4]
  if N==6:x+=[2.3414,.06,2.,.45,-.4,1.]
  return self.wrap(np.array(x))
 def optimize(self,x,iterations=23):
  N=self.N;idx=np.delete(np.arange(len(x)),np.arange(N+2,N+5))
  def fun(a):
   z=x.copy();z[idx]=a
   r=self.evaluate(z,True)
   return np.ones(242)*1.e5 if r is None else r
  print('start',self.k,self.score(x),flush=True)
  r=least_squares(fun,x[idx],bounds=(self.lo[idx]+1.e-7,self.hi[idx]-1.e-7),x_scale='jac',max_nfev=iterations,ftol=1.e-6)
  x[idx]=r.x
  if self.score(x)>-np.inf:
   from scipy.optimize import minimize
   def noise(u):
    z=x.copy();z[N+2:N+5]=u;return -self.score(z)
   x[N+2:N+5]=minimize(noise,x[N+2:N+5],method='Nelder-Mead',options={'maxiter':70}).x
  return x
if __name__=='__main__':
 k=int(sys.argv[1]);M=Model(k);x=M.start(0)
 tm=time.time()
 for _ in range(50):M.score(x)
 print((time.time()-tm)/50,M.score(x),flush=True)
 x=M.optimize(x)
 print(x,M.evaluate(x,detail=True)[:6],flush=True)
 np.save('opt%d.npy'%k,x)
