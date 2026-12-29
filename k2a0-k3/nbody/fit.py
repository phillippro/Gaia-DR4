import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,pandas as pd,ctypes as ct,sys,time
from scipy.optimize import least_squares
from scipy.special import expit
fn=ct.CDLL('./orbit.so').predict
ar=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
fn.argtypes=[ct.c_int,ar,ar,ct.c_int,ar,ct.c_double,ct.c_int];fn.restype=ct.c_int
t,angle,y,s,p=np.loadtxt('al.dat').T
u,v,sv=np.loadtxt('rv.dat').T
d=pd.read_csv('apogee.csv')
times=np.r_[t,u,d.t.values];ix=np.argsort(times);ts=times[ix];inv=np.argsort(ix);n=len(y);N=len(v)
sa,ca=np.sin(angle),np.cos(angle)
X=np.array([sa,ca,p,sa*t/365.25,ca*t/365.25,np.sin(3*angle),np.cos(3*angle),np.sin(5*angle),np.cos(5*angle)]).T
def simulate(q,mode,h=1.25,kep=False,raw=False):
 a=np.zeros((len(ts),6))
 if not fn(mode,np.ascontiguousarray(q,dtype=float),ts,len(ts),a,h,kep):return None
 a=a[inv]
 if not np.isfinite(a).all():return None
 if raw:return a
 return a[:n,0]*ca+a[:n,1]*sa,a[n:,2]
def calc(q,mode,h=1.25,kep=False,jfix=None,detail=False):
 z=simulate(q,mode,h,kep)
 if z is None:return None
 sky,rv=z;H=X.copy();H[:,2]+=sky
 jit=np.exp(q[17:20]) if jfix is None else jfix
 e=np.hypot(s,jit[0]);D=H/e[:,None];g=D.T@D
 b=np.linalg.solve(g,D.T@(y/e));r=y-H@b
 def inst(A,sig,j):
  err=np.hypot(sig,j);w=1/err**2;off=A@w/w.sum()
  return A-off,err,off,np.log(w.sum())
 r1,e1,c1,o1=inst(v-rv[:N],sv,jit[1]);r2,e2,c2,o2=inst(d.rv.values-rv[N:],d.err.values,jit[2])
 ll=[-.5*((R/E)@(R/E)+2*np.log(E).sum()+l) for R,E,l in [(r,e,np.linalg.slogdet(g)[1]),(r1,e1,o1),(r2,e2,o2)]]
 if detail:return b,c1,c2,r,r1,r2,ll
 if jfix is not None:return np.r_[r/e,r1/e1,r2/e2]
 return sum(ll)
def defaults(mode):
 q=np.array([.804,.226,.22,.012,.01,710.5,.261,-351.,.10,2.43,.69,24.067,.18,-3.2,.22,.40,3.26,-2.5,-.6,-1.8])
 if mode==22:q=np.r_[q,.069,.0003,41.29,.45,17,.45,-.7,2.6];q[2]=.155;q[4]=.021
 if mode==31:q=np.r_[q,.012,.00003,41.29,.45,17,.45,-.7,2.6]
 return q
def m_for(A,M,P,F):
 from scipy.optimize import brentq
 return brentq(lambda m:((M+m)*(P/365.2569)**2)**(1/3)*(m/(M+m)-F)-A/28.70,.001,2.)
def init(mode):
 q=defaults(mode)
 q[1]=m_for(.96,q[0],q[11],q[3]/(1+q[3]))
 ft=q[4]+(q[21] if mode==22 else 0)
 q[2]=m_for(7.92,q[0]+q[1],q[5],ft/(1+q[3]+ft))-(q[20] if mode==22 else 0)
 return q
if __name__=='__main__':
 for mode in [3,22,31]:
  q=init(mode);start=time.time()
  for _ in range(100):x=calc(q,mode,detail=True)
  print(mode,q[:5],(time.time()-start)*10,flush=True)
  if x is not None:
   for h in [0.65,.35,1.25]:
    z=simulate(q,mode,h);ref=simulate(q,mode,.18)
    print(h,np.max(abs(z[0]-ref[0]))*28700,np.max(abs(z[1]-ref[1]))*1000)
   for k in [True,False]:
    b,c1,c2,r,r1,r2,ll=calc(q,mode,kep=k,detail=True);print(b[2],r.std(),r1.std(),r2.std(),sum(ll))
