from model import *
from multiprocessing import Pool
M=Model(32)
def attempt(job):
 j,x=job
 p=M.score(x)
 if p<118:return
 f,t,e,a=M.sim(x,.183,1000.)
 print(j,round(p,2),f,round(t),round(e,6),x[4],flush=True)
 if not f:return p,j,x
def long(r):
 p,j,x=r;v=M.sim(x,.183,100000)
 print('long',j,v,flush=True);np.savetxt('runs/32_-4_%d_0.183_100000.txt'%j,[[32,-4,j,.183,100000,*v,0]])
if __name__=='__main__':
 rng=np.random.default_rng(831)
 xs=[]
 for j in range(36):
  x=np.load('coplanar.npy')
  x[-6:]=[rng.uniform(3.894,3.898),rng.uniform(.005,.15),rng.uniform(.1,6.),rng.uniform(.115,.28),rng.uniform(-.4,.2),rng.uniform(2.55,3.13)]
  x[4]+=rng.normal(0,.2)
  xs.append(x)
 np.save('targeted.npy',xs)
 with Pool(4) as pool:
  good=[r for r in pool.map(attempt,enumerate(xs),chunksize=1) if r is not None]
  pool.map(long,sorted(good,reverse=True)[:3])
