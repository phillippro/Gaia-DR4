import numpy as np,rebound,glob,sys,pandas as pd
from scipy.optimize import brentq
def mass(M,P,alpha):
 return brentq(lambda m:m/(M+m)**(2/3)*(P/365.25)**(2/3)-alpha/28.70274,0,100)
def system(x,M):
 order=[7,0] if len(x)==16 else ([16,7,0] if x[16]<x[7] else [7,16,0])
 sim=rebound.Simulation();sim.units=('yr','AU','Msun');sim.add(m=M)
 vals={}
 for j in order:
  P,e,T,alpha,i,w,O=x[j:j+7];m=mass(M,P,alpha)
  if i<0:i=-i;w+=np.pi;O+=np.pi
  a=((M+m)*(P/365.25)**2)**(1/3)
  sim.add(m=m,a=a,e=e,inc=i,omega=w+np.pi,Omega=O,M=-2*np.pi*T/P)
  vals[j]=(a,m,e);M+=m
 sim.move_to_com()
 return sim,vals
def test(z):
 j,x,M,duration=z;sim,vals=system(x,M);initial=sim.energy()
 sim.exit_min_distance=.005;sim.exit_max_distance=10
 start=np.array([o.a for o in sim.orbits()])
 reason='survived';drift=0
 try:
  for t in np.arange(.05,duration+.001,.05):
   sim.integrate(t)
   orb=sim.orbits()
   drift=max(drift,max(abs(o.a/a-1) for o,a in zip(orb,start)))
   if any(o.e>=1 for o in orb):reason='unbound';break
   if drift>.5:reason='axis_change';break
 except rebound.Encounter:reason='close'
 except rebound.Escape:reason='escape'
 return [j,M,reason,sim.t,drift,abs(sim.energy()/initial-1)]
def draws(k):
 return np.vstack([np.load(f)['q'] for f in sorted(glob.glob(f'chain{k}_*.npz'))])
if __name__=='__main__':
 from multiprocessing import Pool
 k,N,duration=map(int,sys.argv[1:]);rng=np.random.default_rng(891+k);q=draws(k)
 with Pool(3) as pool:
  out=pool.map(test,[(i,q[i],rng.normal(.804,.015),duration) for i in rng.choice(len(q),N,replace=False)],chunksize=1)
 d=pd.DataFrame(out,columns=['index','Mstar','outcome','years','max_da','energy_error'])
 print(d.outcome.value_counts(),d.years.median(),d.energy_error.max())
 d.to_csv(f'dyn{k}.csv',index=False)
