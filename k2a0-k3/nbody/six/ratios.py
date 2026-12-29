from model import *
from multiprocessing import Pool
# posterior/prior importance identity using mass conserving transports with unit Jacobian
def transport(x,m,M,u):
 N=m.N
 dm=M.lo[N]+u[0]*(M.hi[N]-M.lo[N])
 host={22:2,31:0,32:0,23:2,33:2}[M.k]
 a=x[:N].copy();a[host]-=np.exp(dm)
 if a[host]<=.08:return None
 delta=np.interp(a[host],grid[:,0],grid[:,3])-np.interp(x[host],grid[:,0],grid[:,3])
 f=x[N:N+2].copy()
 if host==0:f+=delta
 else:f[1]-=delta
 p=M.lo[-6:]+u[1:]*(M.hi[-6:]-M.lo[-6:]);p[3]=np.arccos((2*u[4]-1)*np.cos(.001))
 return np.r_[a,dm,f,x[N+2:],p]
def worker(args):
 k,j,n=args;M=Model(k);m=Model({22:3,31:3,32:22,23:22,33:32}[k])
 a=np.load('chain%d_%d.npy'%(m.k,j))
 rng=np.random.default_rng(967*k+j)
 out=[]
 for i in rng.integers(len(a)//2,len(a),size=n):
  x=a[i,:-1].copy();u=rng.random(7)
  z=transport(x,m,M,u)
  if z is None:continue
  q=M.score(z)
  if not np.isfinite(q):continue
  lp=q-a[i,-1]+m.const-M.const-np.log(np.sin(z[-3]))
  out.append([i,lp,z[m.N],z[-6]])
 if len(out):
  ls=np.array(out)[:,1];print(k,j,len(ls),logsumexp(ls)-np.log(n),np.exp(2*logsumexp(ls)-logsumexp(2*ls)),ls.max(),flush=True)
  np.savetxt('weights%d_%d.txt'%(k,j),out)
 else:print(k,j,'none',flush=True)
if __name__=='__main__':
 with Pool(4) as pool:pool.map(worker,[(k,j,800) for k in (22,32,23,31,33) for j in range(3)],chunksize=1)
