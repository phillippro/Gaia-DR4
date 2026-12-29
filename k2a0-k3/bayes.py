from model import *
import sys
# replace node by w+O, for the inner orbit also subtract n Tp from both w and w+O.
lo[4]=-.9; hi[4]=.9;lo[5]=-4;hi[5]=4;lo[6]= -5;hi[6]=6
seed=q0.copy();seed[4]=-.12;seed[5]=-.65;seed[6]=1.35
fit=run(seed)
def transform(q):
 x=q.copy()
 for j in (0,7):
  x[...,6+j]+=x[...,5+j]
  x[...,5+j]-=tw*x[...,2+j]/x[...,j]
  x[...,6+j]-=tw*x[...,2+j]/x[...,j]
 return x
def unpack(x):
 q=x.copy()
 for j in (0,7):
  q[...,6+j]-=x[...,5+j]
  q[...,5+j]+=tw*x[...,2+j]/x[...,j]
 if x.shape[-1]>16:
  q[...,16]=1/(1/period+x[...,16]/np.ptp(t))
  q[...,18]=q[...,18]*q[...,16]
  q[...,19]=np.exp(q[...,19]);q[...,20]=np.arccos(q[...,20])
 return q
mu=transform(fit.x)
mu[-2:]=[-2.65,-.7]
def rfun(x):
 r,d,*_=likelihood(unpack(x[None]),True)
 return np.r_[r[0]/np.hypot(s,.076),d[0]/np.hypot(sv,.55)]
from scipy.optimize._numdiff import approx_derivative
J=approx_derivative(rfun,mu)[:,:14]
C=np.zeros((16,16));C[:14,:14]=np.linalg.inv(J.T@J)*1.8; C[14,14]=.16**2;C[15,15]=.55**2
L=np.linalg.cholesky(C)
def evaluate(z):
 x=z.copy();x[:,:16]=mu+z[:,:16]@L.T
 if period:
  x[:,16:]=lower+(upper-lower)*z[:,16:]
 q=unpack(x)
 # local priors: no constraints on unwrapped omega+node except one 2pi interval
 m=((q[:,[0,1,2,3,4,7,8,9,10,11,14,15]]>lo[[0,1,2,3,4,7,8,9,10,11,14,15]])&(q[:,[0,1,2,3,4,7,8,9,10,11,14,15]]<hi[[0,1,2,3,4,7,8,9,10,11,14,15]])).all(1)
 m&=(np.abs(x[:,[5,6,12,13]]-mu[[5,6,12,13]])<np.pi).all(1)
 out=np.full(len(x),-np.inf)
 out[m]=likelihood(q[m])+np.log(abs(np.sin(q[m,4]))*np.sin(q[m,11]))
 return out,q
def run_smc(N,seed):
 rng=np.random.default_rng(seed)
 z=rng.normal(size=(N,16))
 if period:z=np.c_[z,rng.random((N,7))]
 # temper from truncated normal proposal to common unnormalized posterior
 post,q=evaluate(z);base=-.5*(z[:,:16]**2).sum(1)
 beta=0;logZ=0;step=0
 while beta<1:
  ratio=post-base
  low=beta;high=1
  for _ in range(25):
   b=(low+high)/2
   h=(b-beta)*ratio;w=np.exp(h-h.max());w/=w.sum()
   if 1/(w@w)<.66*N:high=b
   else: low=b
  if 1-b<1e-6:b=1.
  logZ+=h.max()+np.log(np.exp(h-h.max()).mean())
  ids=np.searchsorted(np.cumsum(w),(np.arange(N)+rng.random())/N)
  z,post,base=z[ids],post[ids],base[ids]
  for k in range(14):
   ii,jj=rng.integers(0,N,(2,N))
   y=z.copy()
   sl=slice(16,None) if period and k%3==0 else slice(0,16) if k%3==1 else slice(None)
   y[:,sl]+=2.38/np.sqrt(2*y[:,sl].shape[1])*(z[ii,sl]-z[jj,sl])+rng.normal(size=y[:,sl].shape)*.003
   if period:
    y[:,16:]=1-abs((y[:,16:]%2)-1)
    for j in [18,21,22]:y[:,j]=(z[:,j]+rng.normal(0,.06,N))%1 if k%3!=1 else z[:,j]
   p,_=evaluate(y);a=-.5*(y[:,:16]**2).sum(1)
   ok=np.log(rng.random(N))<b*(p-post)+(1-b)*(a-base)
   z[ok]=y[ok];post[ok]=p[ok];base[ok]=a[ok]
  beta=b;step+=1
  print(step,beta,logZ,ok.mean(),flush=True)
  if step>100:raise RuntimeError
 vals,q=evaluate(z)
 np.savez(f'chain{int(period)}_{seed}.npz',q=q,logZ=logZ,logpost=vals)
if __name__=='__main__':
 period=float(sys.argv[1]);lower=np.array([-.5,0,-.5,np.log(.002),-1,-np.pi,-np.pi]);upper=np.array([.5,.9,.5,np.log(.5),1,np.pi,np.pi])
 run_smc(int(sys.argv[2]),int(sys.argv[3]))
