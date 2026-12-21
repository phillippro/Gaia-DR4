import numpy as np,ctypes as ct,sys
from scipy.special import logsumexp
C=ct.CDLL('./model.so').calc
C.restype=None
R=np.ascontiguousarray(np.loadtxt('nightly.csv',delimiter=',',skiprows=1)[:,:4]);R[:,0]-=2458700
A=np.ascontiguousarray(np.loadtxt('ast.txt'))
def ev(x,mode=1):
 x=np.ascontiguousarray(x);o=np.empty((len(x),2))
 C(len(x),17,len(R),len(A),*[ct.c_void_p(d.ctypes.data) for d in (R,A,x,o)],mode)
 return o
bands=[(0,0),(110,137),(180,225),(580,730),(30,41),(730,10957)]
def sample(j,seed,n):
 rng=np.random.default_rng(seed);lo,hi=bands[j]
 def physical(u):
  x=u.copy();x[:,:9]=.1*200**u[:,:9];x[:,9]=.5*400**u[:,9]
  x[:,10]=lo*(hi/max(1,lo))**u[:,10];x[:,11]=(.2*101**u[:,11]-.2) if j else 0
  x[:,12]=.8*(1-(1-u[:,12])**(1/3))
  x[:,[13,14,16]]*=2*np.pi;x[:,15]=2*u[:,15]-1
  return x
 U=rng.random((n,17));L=ev(physical(U),0)[:,0];Z=0
 for stage in range(2 if j else 1):
  if stage:L=np.c_[L,ev(physical(U))[:,1]]
  temp=0
  while temp<1:
   r=L if not stage else L[:,1];step=1-temp
   while 2*logsumexp(step*r)-logsumexp(2*step*r)<np.log(.72*n):step*=.7
   temp=min(1,temp+step);norm=logsumexp(step*r);Z+=norm-np.log(n)
   idx=np.searchsorted(np.cumsum(np.exp(step*r-norm)),(np.arange(n)+rng.random())/n)
   U=U[idx];L=L[idx]
   for rep in range(12):
    cols=([0,1,2,3,4,5,6,7,8,9],[10,11,12,13,14],[10,13,14],[11,12,15,16])[rep%4]
    if not j:cols=rng.choice(10,4,replace=False)
    q=U.copy();a,b=rng.integers(n,size=(2,n));z=U[:,cols]+rng.choice([.25,.65,1.],(n,1))*(U[a][:,cols]-U[b][:,cols])+rng.normal(0,.0005,(n,len(cols)))
    q[:,cols]=1-abs(1-z%2)
    W=ev(physical(q),stage)
    if not stage:W=W[:,0];diff=temp*(W-L)
    else:diff=W[:,0]-L[:,0]+temp*(W[:,1]-L[:,1])
    ok=np.log(rng.random(n))<diff;U[ok]=q[ok];L[ok]=W[ok]
  if not stage:rv=Z
 x=physical(U);np.save(f'b{j}_{seed}',x)
 print(j,seed,round(rv,3),round(Z,3),np.round(np.median(x[:,10:13],0),3),flush=True)
if __name__=='__main__':
 for seed in range(int(sys.argv[1]),int(sys.argv[2])):
  for j in range(6):sample(j,seed*10+j,int(sys.argv[3]))
