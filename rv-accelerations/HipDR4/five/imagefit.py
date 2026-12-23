"""Conditional fit if the NIRC2 source is the same body as the astrometric perturber."""
from extended import Extended, imaging
import bayes as b
from pathlib import Path
import numpy as np
import multiprocessing as mp

class Position(Extended):
 def __call__(self,x):
  ll,z,ph,o,m,q,i=self.full(x)
  return ll+imaging(o,m,q,i,z[:,2])

def run(args):
 kind,r=args
 out=Path('imagefit')/f'70253_{kind}_{r}.npz'
 if out.exists():return
 seed=70253+1000000*r+100000*list(b.DIM).index(kind)
 L=Position(70253,kind,'cal')
 x,t=b.smc(L,1800,25,seed)
 ll,z,ph,o,star,q,inner=L.full(x)
 np.savez_compressed(out,x=x,trace=t,like=z,photo=ph,orbit=o,M1=star,q=q,inner=inner,null=np.nan,seed=seed,mode='cal')
 print(kind,r,t[-1],np.percentile(o[:,0,0],[16,50,84]),flush=True)

if __name__=='__main__':
 Path('imagefit').mkdir(exist_ok=True)
 with mp.Pool(3) as p:list(p.imap_unordered(run,[(k,r) for r in range(21,24) for k in ('single','stellar','twin')]))
