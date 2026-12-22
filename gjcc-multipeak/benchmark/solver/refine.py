"""Local eccentric orbit refinement from a candidate period. Python 3, NumPy, C++17."""
import os,ctypes as ct,subprocess
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
cpp=D/'kepler.cpp';so=D/'_kepler.so'
if not so.exists() or so.stat().st_mtime<cpp.stat().st_mtime:
    tmp=D/f'_kepler.{os.getpid()}.tmp'
    subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3','-ffp-contract=fast','-fno-math-errno','-march=native','-shared','-fPIC',str(cpp),'-o',str(tmp)],check=True)
    os.replace(tmp,so)
_batch=ct.CDLL(str(so)).kepler_batch
_batch.restype=None
_batch.argtypes=[ct.c_int]*2+[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]*7+[ct.c_int]
NAMES='period parallax sigma_parallax ecc sigma_e a0 sigma_a0 sigma_i chi2 clip sigma_period inclination'.split()
def refine(t,psi,pf,Y,sig,P0,clip=True):
    """Return marginal formal errors without residual scaling. Inputs in years, radians, dimensionless, mas, mas and days."""
    a=[np.ascontiguousarray(z,dtype=np.float64) for z in (t,psi,pf,Y,sig,P0)]
    t,psi,pf,Y,sig,P0=a
    n=len(t);N=len(P0)
    if Y.shape!=(N,n) or P0.shape!=(N,) or n<14 or any(z.shape!=(n,) for z in [t,psi,pf,sig]):
        raise ValueError('Need (N,n) Y, length n >= 14 t,psi,pf,sig and length N period seeds')
    if not all(np.isfinite(z).all() for z in a[:-1]) or np.any(sig<=0) or np.any(np.diff(t)<0) or not t[-1]>t[0]:
        raise ValueError('Invalid observations, time order, span or sigmas')
    out=np.empty((N,len(NAMES)))
    _batch(N,n,*a,out,int(clip))
    d=dict(zip(NAMES,out.T));d['clip']=d['clip'].astype(int)
    return d
