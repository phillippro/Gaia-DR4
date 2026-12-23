"""Independent refit without the most influential Gaia transit selected in robust.py."""
from pathlib import Path
import numpy as np
import pandas as pd
import multiprocessing as mp
import bayes as b

class Omit(b.Like):
 def __init__(self):
  super().__init__(62350,'single','cal')
  scans=pd.read_csv('tables/hip62350_scans.csv')
  j=int(scans.loc[scans.loo_weight_N.idxmin(),'index'])
  assert j==68 and abs(scans.year[j]-2019.96901)<1.e-4
  d=self.d
  keep=np.arange(len(d['al']))!=j
  Q,R=np.linalg.qr(d['Q'][keep])
  assert np.min(abs(np.diag(R)))>1.e-6
  y=d['base'][keep]+float(d['par'])*d['pl0'][keep];y-=Q@(Q.T@y)
  p=d['pl0'][keep];p-=Q@(Q.T@p)
  par=(y@p)/(p@p)
  self.args=[*Q.shape,*d['Z'].shape,float(par)]+[np.ascontiguousarray(t) for t in (d['al'][keep],Q.T,p,y-par*p,d['vr'],d['Z'].T,d['rv'])]

def run(rep):
 out=Path('omit')/f'62350_single_{rep}.npz'
 if out.exists():return
 L=Omit();seed=50000000+62350+rep*1000000
 x,t=b.smc(L,2400,28,seed)
 ll,z,ph,o,star,q,inner=L.full(x)
 np.savez_compressed(out,x=x,trace=t,like=z,photo=ph,orbit=o,M1=star,q=q,inner=inner,null=L.baseline(),seed=seed,mode='cal')
 print(seed,t[-1],np.percentile(o[:,0,0],[16,50,84]),np.percentile(q*star*1047.3486,[16,50,84]),flush=True)

if __name__=='__main__':
 Path('omit').mkdir(exist_ok=True)
 with mp.Pool(3) as p:list(p.imap_unordered(run,range(3)))
