"""Separate SMC integrations on equal log-period intervals around two profile solutions."""
from bayes import *
import multiprocessing as mp
centres={62350:[7.331125,5.81374],46754:[10.3924,18.818]}
class Window(Like):
 def __init__(self,h,c):
  super().__init__(h,'single','cal')
  self.c=c
 def physical(self,x):
  xx=x.copy()
  xx[:,0]=(np.log(self.c/3.)+.16*(xx[:,0]-.5))/np.log(100/3.)
  return super().physical(xx)
def runwin(row):
 h,k,r,free=row
 seed=int(free)*30000000+h+10000000+k*1000000+r*100000
 p=Path('freewin' if free else 'windows')/f'{h}_w{k}_{r}.npz'
 if p.exists():return
 L=Window(h,centres[h][k])
 if free:L.mode='free'
 st=time.time()
 x,t=smc(L,1500,24,seed)
 ll,z,ph,b,star,q,inner=L.full(x)
 np.savez_compressed(p,x=x,trace=t,like=z,photo=ph,orbit=b,M1=star,q=q,inner=inner,null=L.baseline(),seed=seed,mode=L.mode)
 print(h,k,r,t[-1],round(time.time()-st,1),flush=True)
if __name__=='__main__':
 Path('windows').mkdir(exist_ok=True);Path('freewin').mkdir(exist_ok=True)
 with mp.Pool(3) as pool:
  list(pool.imap_unordered(runwin,[(h,k,r,free) for r in range(3) for h in centres for k in [0,1] for free in ([False,True] if h==62350 else [False])]))
