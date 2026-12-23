"""Sensitivity to period limits and the measured position of the Keck source."""
import bayes as b
import numpy as np
from geometry import companion
from extra import assess
import time, multiprocessing as mp
from pathlib import Path
class Extended(b.Like):
 def physical(self,x):
  xx=x.copy()
  xx[:,0]*=np.log(500/3)/np.log(100/3)
  return super().physical(xx)
def imaging(orb,M1,q,inner,pi,rho=748.,pa=174.7,sr=30.,sp=3.):
 east,north=companion(orb,M1,q,pi,2022.116,inner)
 r=np.hypot(east,north)
 angle=np.degrees(np.arctan2(east,north))%360
 dpa=(angle-pa+180)%360-180
 return -.5*(((r-rho)/sr)**2+(dpa/sp)**2)
def run(args):
 hip,kind,rep=args
 out=Path('extended')/f'{hip}_{kind}_{rep}.npz'
 if out.exists():return
 seed=hip+1000000*rep+100000*b.DIM[kind]
 clock=time.time()
 L=Extended(hip,kind,'cal')
 x,t=b.smc(L,1900,25,seed)
 ll,z,ph,o,star,q,inner=L.full(x)
 np.savez_compressed(out,x=x,trace=t,like=z,photo=ph,orbit=o,M1=star,q=q,inner=inner,null=L.baseline(),seed=seed,mode='cal')
 print(hip,kind,rep,round(t[-1,1],2),np.percentile(o[:,0,0],[16,50,84]).round(2),round(time.time()-clock,1),flush=True)
if __name__=='__main__':
 Path('extended').mkdir(exist_ok=True)
 tasks=[(h,k,r) for r in range(11,14) for h,k in [(70253,'stellar'),(70253,'single'),(89558,'stellar'),(89558,'single'),(70253,'twin')]]
 with mp.Pool(3) as p:list(p.imap_unordered(run,tasks))
