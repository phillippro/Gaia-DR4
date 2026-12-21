from model import *
r=np.load('response.npz');J=r['J'];base=r['base'];idx=[np.flatnonzero(r['ids']==i) for i in I]
def response(a,k=0,ps=0):
 al,ac=orbit(a,a[:,5],a[:,6],a[:,7],r['t'],r['h'])
 delta=al*J[ps,0,k]+ac*J[ps,1,k]+base
 return np.array([np.median(delta[:,i],axis=1) for i in idx]).T-y
def gain(S,Y):
 s=S@Q;u=Y@Q
 return (s*u).sum(1)/(s*s).sum(1)
def truth(a):
 return orbit(a,a[:,5],a[:,6],a[:,7])[0]
def bank(seed,N):
 rng=np.random.default_rng(seed);a=rv[rng.integers(len(rv),size=N)]
 ci=rng.uniform(-1,1,N);node=rng.uniform(0,2*np.pi,N);alpha=project(a)/np.sqrt(1-ci**2)
 f=(alpha/25.17)**3/(a[:,0]/365.25)**2;m=np.zeros(N)
 for _ in range(10):m=(f*(.7+m)**2)**(1/3)
 A=np.c_[a[:,:5],ci,node,alpha,m*1047.35]
 return A[np.argsort(A[:,-1])]
def limit(A,B,Y,prior=None):
 # posterior quantiles via common RV + orientation samples
 B=B@Q;bb=(B*B).sum(1)
 out=[]
 for i in range(0,len(Y),48):
  z=Y[i:i+48]@Q
  D=bb[:,None]+(z*z).sum(1)-2*B@z.T
  W=(D/D.min(0))**(-df/2)
  if prior is not None:W*=prior[:,None]
  W/=W.sum(0)
  cdf=W.cumsum(0)
  for j in range(len(z)):
   ii=np.searchsorted(cdf[:,j],[.16,.5,.84,.95])
   out.append([*A[ii,-1],1/(W[:,j]@W[:,j]),W[A[:,-1]>5.88,j].sum()])
 return np.array(out)
if __name__=='__main__':
 from pathlib import Path
 for seed in [311,812]:
  A=bank(seed,80000)
  for k in [-1,0,1,2]:
   B=np.vstack([(truth(b) if k<0 else response(b,k)) for b in np.array_split(A,80)])
   print('observed',seed,k,limit(A,B,y[None,:]),flush=True)
   if k==-1:np.savez('bank%d.npz'%seed,A=A,B=B)
