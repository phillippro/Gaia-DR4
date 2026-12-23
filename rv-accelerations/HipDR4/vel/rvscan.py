"""RV-only trend and circular competing periods for quality diagnostics."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import ctypes as ct
import numpy as np,pandas as pd
from scipy.special import gammaincc
from scipy.optimize import minimize_scalar
I=ct.c_int;D=ct.c_double
fn=ct.CDLL(str(Path('period.so').resolve())).scan
def arr(dtype):return np.ctypeslib.ndpointer(dtype, ndim=1, flags='C_CONTIGUOUS')
fn.argtypes=[I,I,arr(np.int32),arr(float),arr(float),arr(float),D,D,I,ct.POINTER(D)];fn.restype=D
def one(h):
 sid=h.source_id.values[0]
 h=h[h.robust]
 t=h.t.to_numpy(float);v=h.rv.to_numpy(float);e=h.err.to_numpy(float)
 n=len(h);ninst=h.inst.nunique()
 base=dict(source_id=int(sid),n=n,ni=ninst,nu=n-ninst)
 if n<=ninst:return base
 t=t-t.mean();span=np.ptp(t)
 idx=np.unique(h.inst.to_numpy(),return_inverse=True)[1].astype(np.int32)
 w=e**-2;we=1/e
 X=np.eye(ninst)[idx]*we[:,None]
 y=v*we
 Q=X/np.sqrt(np.sum(X**2,axis=0))
 yr=y-Q@(Q.T@y)
 z0=yr@yr
 base.update(span_yr=span,chi_flat=z0,p_flat=gammaincc(.5*(n-ninst),.5*z0))
 if n<5 or n-ninst<4 or span<.1:return base
 lin=t*we;lin=lin-Q@(Q.T@lin)
 slope=lin@yr/(lin@lin);eslope=1/np.linalg.norm(lin)
 r=yr-lin*slope
 x2=.5*we*t**2;x2=x2-Q@(Q.T@x2);x2-=lin*(lin@x2/(lin@lin))
 if np.linalg.norm(x2)<1e-12:return base
 curve=x2@r/(x2@x2);ecurve=1/np.linalg.norm(x2)
 z2=r-x2*curve
 base.update(slope=slope,sigma_slope=eslope,ddot=curve,sigma_ddot=ecurve,
             dchi_slope=z0-r@r,dchi_curve=r@r-z2@z2,chi_quadratic=z2@z2)
 if n<10 or n-ninst<7 or span<2:return base
 def residual(f,full=False):
  phase=t*(2*np.pi*f)
  Z=np.column_stack((np.sin(phase),np.cos(phase)))*we[:,None]
  Z-=Q@(Q.T@Z)
  beta=np.linalg.lstsq(Z,yr,rcond=1e-11)[0]
  a=yr-Z@beta
  if full:return a@a,np.linalg.norm(beta)
  return a@a
 def best(lo,hi,N):
  peak=D(0)
  val=fn(n,ninst,idx,np.ascontiguousarray(t),np.ascontiguousarray(v),np.ascontiguousarray(w),lo,hi,N,ct.byref(peak))
  assert val>=0
  f=peak.value
  dv=abs((z0-residual(f))-val)
  assert dv<1e-6*(1+z0),(sid,dv,z0)
  df=(hi-lo)/(N-1)
  res=minimize_scalar(residual,method='bounded',bounds=(max(f-df,lo),min(f+df,hi)),options={'xatol':1.e-10})
  if res.fun<z0-val:f=res.x
  a,K=residual(f,True)
  return 1/f,a,K
 pl,zl,kl=best(.02,.2,151)
 pm,zm,km=best(.2,.4,105)
 ps,zs,ks=best(.4,365.25,max(100,int(np.ceil(6*span*(365.25-.4)))+1))
 base.update(P_long_yr=pl,K_long=kl,chi_long=zl,P_mid_yr=pm,K_mid=km,chi_mid=zm,P_short_d=ps*365.25,K_short=ks,chi_short=zs,dchi_long=z0-zl,dchi_long_vs_line=r@r-zl,dchi_short_vs_long=zl-zs)
 # Positive gain means the short-period circular hypothesis beats the long one.
 # This is only a warning with no multiple-testing FAP.
 base.update(short_warn=(zl-zs>25 and z0-zs>50 and zs<.5*zl),long_curve=(r@r-zl>16 and z0-zl>25 and min(zm,zs)>zl and zl<3*(n-ninst-3)))
 return base
def main():
 import sys
 partial='--partial' in sys.argv
 d=pd.read_parquet('rv_partial.parquet' if partial else 'rv.parquet')
 filename='scan_partial.csv' if partial else 'rvscan.csv'
 rows=[]
 for j,(sid,g) in enumerate(d.groupby('source_id')):
  rows.append(one(g))
  if j%1000==0:print(j,flush=True)
 q=pd.DataFrame(rows)
 print(q[['short_warn','long_curve']].sum())
 print('scanned',q.P_long_yr.notna().sum(),'var1e-5',q.p_flat.lt(1.e-5).sum())
 print(q[q.long_curve.eq(True)].nsmallest(5,'K_long').to_string(index=False))
 q.to_csv(filename,index=False)
if __name__=='__main__':main()
