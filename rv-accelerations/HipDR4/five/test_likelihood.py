"""Check every target against NumPy's linear least squares independent of the compiled solver."""
import numpy as np
from bayes import Like,TARGETS,DIM
from extra import velocity
from scipy.optimize import brentq
def check(L):
 d=L.d
 for seed in [34,98]:
  x=np.random.default_rng(seed).random((1,L.dim))
  _,z,_,orbits,_,_,_=L.full(x)
  p=d['pl0'].copy()
  t,s,c,_=d['al'].T
  v=np.zeros_like(d['rv'])
  for P,e,m,ci,node,w,a,K in orbits[0]:
   def anomaly(tt):
    return np.array([brentq(lambda E:E-e*np.sin(E)-M,M-1,M+1) for M in m+2*np.pi*tt/P])
   E=anomaly(t)
   nu=np.arctan2(np.sin(E)*np.sqrt(1-e*e),np.cos(E)-e)
   radius=a*(1-e*np.cos(E))
   p+=radius*(np.cos(nu+w)*(s*np.sin(node)+c*np.cos(node))+ci*np.sin(nu+w)*(s*np.cos(node)-c*np.sin(node)))
   E=anomaly(d['vr'][:,0]);nu=np.arctan2(np.sin(E)*np.sqrt(1-e*e),np.cos(E)-e)
   v+=K*(np.cos(nu+w)+e*np.cos(w))*d['vr'][:,3]
  D=np.column_stack((p,d['Q']))
  y=d['base']+d['par']*d['pl0']
  coeff=np.linalg.lstsq(D,y,rcond=None)[0]
  r=d['rv']-v
  r-=d['Z']@np.linalg.lstsq(d['Z'],r,rcond=None)[0]
  np.testing.assert_allclose(z[0,2:5],[coeff[0],np.sum((y-D@coeff)**2),r@r],rtol=1e-8,atol=1e-6)
  np.testing.assert_allclose(velocity(orbits,d['vr'][:,0])[0],v/d['vr'][:,3]*1000,rtol=1e-8,atol=1e-6)
if __name__=='__main__':
 for h in TARGETS:
  for k in DIM:check(Like(h,k))
  print(h,'all models passed the independent linear and Kepler tests')
 from mixed import Mixed
 check(Mixed())
 for h in TARGETS:
  g=Like(h,'stellar').d['grid'][100:]
  q=np.arange(100,1001)/1000
  for channel in (2,3):
   beta=q/(1+q)-g[:,channel]
   assert np.min(beta)>=-1.e-7 and np.max(beta)<=.5000001
   assert abs(beta[-1]-.5)<1.e-7
 print('Mixed orbit, non-negative light fractions and twin limit passed')
