from model import *
from multiprocessing import Pool
def init(k):
 M=Model(k)
 x=np.load('trial31.npy' if k==31 else 'opt%d.npy'%k)
 if k in (31,32,33):x=M.optimize(x,9)
 print('init',k,M.score(x),M.evaluate(x,h=M.h/2),flush=True)
 def res(z):
  r=M.evaluate(z,True)
  if r is None:return M.evaluate(x,True)
  return r
 J=approx_derivative(res,x,method='2-point')
 N=M.N
 sig=np.r_[[.065,.05,.05],[.9]*(N-3),[.5,.5,.09,.16,.4],[2,.02,.05,.05,.6,.08,.03,.09,.4,.09,.5,.2],np.tile([.32,.22,1,.6,1,1],N-3)]
 C=np.linalg.inv(J.T@J+np.diag(sig**-2))
 np.savez('init%d'%k,x=x,C=C)
def run(job):
 k,seed,iters=job;M=Model(k);d=np.load('init%d.npz'%k)
 x=d['x'];C=d['C'];N=M.N;o=M.O
 rng=np.random.default_rng(741*k+seed);lp=M.score(x);assert np.isfinite(lp)
 blocks=[np.arange(len(x)),np.arange(o+12),np.arange(N+2,o),np.r_[0:3,N:N+2]]
 for i in range(N-3):
  j=o+12+i*6;blocks.extend([np.r_[3+i,j:j+6],np.r_[j:j+6]])
 def factors(c):
  P=np.linalg.inv(c)
  return [np.linalg.cholesky(np.linalg.inv(P[np.ix_(ii,ii)]))*2.38/np.sqrt(len(ii)) for ii in blocks]
 F=factors(C);scale=np.ones(len(F))*.65
 out=[];acc=np.zeros(len(F));num=acc.copy()
 for i in range(iters):
  b=rng.integers(len(F));idx=blocks[b];new=x.copy()
  new[idx]+=scale[b]*(F[b]@rng.normal(size=len(idx)))
  M.wrap(new);p=M.score(new)
  ok=np.log(rng.random())<p-lp
  if ok:x=new;lp=p
  num[b]+=1;acc[b]+=ok
  if i<iters//2:scale[b]=np.clip(scale[b]*np.exp(.055*(ok-.26)),.008,5.)
  out.append(np.r_[x,lp])
  if i in [699,1499,2499] and i<iters//2:
   a=np.array(out)[:,:-1];a[:,M.angles]=np.unwrap(a[:,M.angles],axis=0)
   F=factors(.34*C+.66*np.cov(a.T))
  if (i+1)%1000==0:
   np.save('chain%d_%d'%(k,seed),out)
   print(k,seed,i+1,round(lp,2),np.round(acc/num,2),flush=True)
if __name__=='__main__':
 ks=list(map(int,sys.argv[1:]))
 with Pool(7) as pool:
  pool.map(init,ks)
  pool.map(run,[(k,s,6000 if k!=3 else 10000) for s in range(3) for k in ks],chunksize=1)
