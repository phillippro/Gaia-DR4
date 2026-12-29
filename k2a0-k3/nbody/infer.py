from fit import *
from scipy.optimize._numdiff import approx_derivative
from scipy.linalg import cholesky
names='mA mB mC fB fC Pw ew Tw iw ww Lw Pb eb Tb ib wb Lb lnAL lnRV lnAPO mD fD Px ex Tx ix wx Lx'.split()
flux=[3,4,21]
def decode(z):
 q=z.copy()
 for j in flux:
  if len(z)>j:q[j]=np.exp(z[j])
 return q
def encode(q):
 z=q.copy()
 for j in flux:
  if len(z)>j:z[j]=np.log(q[j])
 return z
def pri(q,mode):
 # Priors on physical masses and ln F_G
 r=[(q[0]-.804)/.05]
 for j in [1,2]+([20] if mode!=3 else []):
  h=j+2 if j<3 else 21
  r.append((np.log(q[h])-4*np.log(q[j]/q[0]))/1.15)
 return np.array(r)
def bounds(mode):
 lo=np.array([.55,.09,.035,-16,-16,680,.1,-420,.002,-.8,-.5,23.8,.01,-8,.02,-2,2.,-5,-4,-3.5,.002,-28,39.,.001,-21.,.005,-4,-2.])
 hi=np.array([1.1,.45,.45,-1.6,-1.6,750,.45,-280,.5,5.48,1.8,24.35,.5,1,.55,2.8,4.5,-1,1,.5,.23,-1.6,44.,.86,21.,3.137,2.283,4.283])
 n=20 if mode==3 else 28
 return lo[:n],hi[:n]
def score(x,mode,kep=False,parts=False):
 lo,hi=bounds(mode)
 if np.any(x<=lo) or np.any(x>=hi):return -np.inf
 q=decode(x)
 if mode==22 and q[20]>q[2]:return -np.inf
 ll=calc(q,mode,kep=kep)
 if ll is None:return -np.inf
 lp=-.5*sum(pri(q,mode)**2)+np.log(np.sin(q[8])*np.sin(q[14])*(np.sin(q[25]) if mode!=3 else 1))
 return ll+lp if not parts else (ll,lp)
def best(mode,kep=False,start=None):
 x=encode(init(mode)) if start is None else start.copy()
 lo,hi=bounds(mode)
 def fun(z):
  q=decode(z)
  r=calc(q,mode,kep=kep,jfix=[.068,.6,.12])
  if r is None:return np.full(len(ts)+len(pri(q,mode)),1e6)
  return np.r_[r,pri(q,mode)]
 ix=np.where(~np.isin(np.arange(len(x)),[17,18,19]))[0]
 def aux(v):
  z=x.copy();z[ix]=v;return fun(z)
 res=least_squares(aux,x[ix],bounds=(lo[ix],hi[ix]),max_nfev=55,x_scale='jac',ftol=1e-6)
 x[ix]=res.x
 print('LS',mode,kep,res.nfev,score(x,mode,kep),decode(x),flush=True)
 return x
def covariance(x,mode,kep=False):
 def r(z):
  q=decode(z);d=calc(q,mode,kep=kep,jfix=np.exp(x[17:20]))
  if d is None:return np.full(len(ts)+len(pri(q,mode)),1e6)
  return np.r_[d,pri(q,mode)]
 J=approx_derivative(r,x,method='2-point')
 sig=np.array([.05,.035,.04,1,1,2,.015,3,.08,.8,.06,.03,.08,1,.05,.4,.08,.085,.19,.6,.04,1,.45,.32,6,.8,1.,1.])[:len(x)]
 return np.linalg.inv(J.T@J+np.diag(sig**-2))
def walk(mode,seed,kep,steps):
 tag=str(mode)+('K' if kep else '')+'_'+str(seed)
 rng=np.random.default_rng(8800+seed)
 x=encode(init(mode))
 if mode==22:
  if seed==2:x[25]=2.65;x[26]=-1.7;x[27]=1.7;x[24]=10
  if seed==3:x[23]=.22;x[24]=-5;x[26]=.1;x[27]=.4
  if seed==4:x[25]=1.2;x[24]=4;x[26]=-1;x[27]=2.3
 if mode==3:x[9]+=rng.normal(0,.2)
 if mode!=31:x=best(mode,kep,x)
 if not np.isfinite(score(x,mode,kep)):
  if mode==22:x[20]=min(x[2]*.8,x[20])
  x=np.clip(x,bounds(mode)[0]+1e-6,bounds(mode)[1]-1e-6)
 if mode==31:
  x[25]=[2.96,.2,2.8,1.5][seed-1];x[23]=.05;x[17:20]=[-1.2,.6,.3]
  # Broad pilot and proposal metric from unperturbed orbits
  opts=[]
  for _ in range(500):
   z=x.copy();z[20]=rng.uniform(.003,.05);z[21]=4*np.log(z[20]/z[0]);z[22]=rng.uniform(40,43);z[23]=rng.uniform(.01,.65);z[24]=rng.uniform(-19,19);z[26:28]=rng.uniform(-1,2,2)
   val=score(z,mode,kep)
   if np.isfinite(val):opts.append((val,z))
  print('pilot',len(opts),flush=True)
  x=max(opts,key=lambda a:a[0])[1]
 C=covariance(x,mode,kep or mode==31);lp=score(x,mode,kep)
 assert np.isfinite(lp)
 chain=[];accepted=0;blocks=[np.arange(len(x)),np.arange(17),np.arange(17,20)]
 if mode!=3:blocks.extend([np.arange(20,28),np.arange(22,28)])
 def metrics(C):
  P=np.linalg.inv(C)
  return [np.linalg.cholesky(np.linalg.inv(P[np.ix_(j,j)])) for j in blocks]
 L=metrics(C);factor=np.ones(len(blocks))*(.15 if mode==31 else .8)
 for i in range(steps):
  j=rng.integers(len(blocks));idx=blocks[j]
  z=x.copy();z[idx]+=factor[j]*2.38/np.sqrt(len(idx))*(L[j]@rng.normal(size=len(idx)))
  ls=score(z,mode,kep)
  ok=np.log(rng.random())<ls-lp
  if ok:x=z;lp=ls;accepted+=1
  if i<steps//3:factor[j]=np.clip(factor[j]*np.exp(.065*(ok-.25)),.002,2.)
  chain.append(np.r_[x,lp])
  if (i+1)%1000==0:
   print(tag,i+1,accepted/(i+1),lp,factor,flush=True)
   np.save('run'+tag+'.npy',chain)
if __name__=='__main__':walk(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
