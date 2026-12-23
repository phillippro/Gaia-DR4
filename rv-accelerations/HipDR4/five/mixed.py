"""NIRC2-conditioned luminous outer body plus an unseen inner companion."""
import numpy as np
from bayes import TAU,logu,smc
from extended import Extended,imaging
from geometry import companion
from pathlib import Path
import multiprocessing as mp

def position(o,m,q,inner,parallax,sr=30.,sp=3.):
 u,v=companion(o,m,q,parallax,2022.116,inner)
 r,s=companion(o[:,1:],m,inner,parallax,2022.116)
 u+=r*inner/(1+inner);v+=s*inner/(1+inner)
 return -.5*(((np.hypot(u,v)-748)/sr)**2+(((np.degrees(np.arctan2(u,v))-174.7+180)%360-180)/sp)**2)

class Mixed(Extended):
 def __init__(self):
  super().__init__(70253,'double','cal')
  self.dim=16
 def physical(self,x):
  b,star,_,inner,_=super().physical(x)
  q=logu(x[:,6],.1,.8)
  p=b[:,0,0];pi=b[:,1,0];ei=b[:,1,1]
  ratio=(pi/p)**(2/3)*((1+inner)/(1+inner+q))**(1/3)
  e=x[:,1]*np.minimum(.93,1-ratio*(1+ei))
  b[:,0,1]=e
  j=(q*1000).astype(int)
  g=self.d['grid']
  flux=g[j]+(q*1000-j)[:,None]*(g[j+1]-g[j])
  bg=q/(1+q)-flux[:,2];br=(q/(1+q)-flux[:,3])*(1-x[:,15])
  rel=np.cbrt(p*p*star*(1+q+inner))
  b[:,0,6]=rel*(q/(1+inner+q)-bg)
  b[:,0,7]=TAU*4.74047046*rel*(q/(1+inner+q)-br)*np.sqrt((1-b[:,0,3]**2)/(1-e*e))/p
  b[:,1,6]*=1-bg;b[:,1,7]*=1-br
  return b,star,q,inner,flux[:,0]
 def __call__(self,x):
  ll,z,ph,o,m,q,i=self.full(x)
  return ll+position(o,m,q,i,z[:,2])

def run(rep):
 out=Path('imagefit')/f'70253_mixed_{rep}.npz'
 if out.exists():return
 seed=70253+1000000*rep
 L=Mixed()
 x,t=smc(L,2100,28,seed)
 ll,z,ph,o,star,q,inner=L.full(x)
 np.savez_compressed(out,x=x,trace=t,like=z,photo=ph,orbit=o,M1=star,q=q,inner=inner,null=np.nan,seed=seed,mode='cal')
 print(rep,t[-1],np.percentile(o[:,0,0],[16,50,84]),flush=True)
if __name__=='__main__':
 Path('imagefit').mkdir(exist_ok=True)
 with mp.Pool(3) as p:list(p.imap_unordered(run,range(26,29)))
