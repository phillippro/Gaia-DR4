"""Weighted local Keplerian search. Run refine.py --build to compile in advance."""
import ctypes as ct, hashlib, os, subprocess, tempfile
from pathlib import Path
from functools import lru_cache
import numpy as np
FIELDS='period gain ecc rchi phase snr gap cvgain outlier boundary phasegap cond sigp vmax robust chi0'.split()
@lru_cache(maxsize=1)
def build():
    src=Path(__file__).resolve().with_suffix('.cpp')
    flags=['-std=c++17','-O3','-ffp-contract=off','-fno-math-errno','-fPIC','-shared']
    cxx=os.getenv('CXX','g++')
    key=hashlib.sha256(src.read_bytes()+repr((flags,cxx)).encode()).hexdigest()[:18]
    dest=src.parent/'.build'
    dest.mkdir(exist_ok=True)
    lib=dest/('refine_'+key+'.so')
    if not lib.exists():
        fd,name=tempfile.mkstemp(dir=dest,suffix='.tmp.so')
        os.close(fd)
        try:
            subprocess.run([cxx,*flags,str(src),'-o',name],check=True)
            os.replace(name,lib)
        finally:
            Path(name).unlink(missing_ok=True)
    fn=ct.CDLL(str(lib)).refine_peaks
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_int,ptr,ptr,ptr,ptr,ptr];fn.restype=ct.c_int
    return fn
def refine(a,Y,periods,clean):
    """a=(N,5) [time_yr, psi, parallax_factor, sigma_AL, unused], Y=(B,N), periods=(B,K) days, clean=(B,K) in {0,1}.
    Each branch uses one of two baselines: 5-parameter (0), with scan harmonics (1)."""
    a,Y,periods,clean=(np.ascontiguousarray(u,dtype=np.float64) for u in (a,Y,periods,clean))
    n,b=len(a),len(Y)
    if n<17 or a.shape!=(n,5) or Y.shape!=(b,n) or periods.ndim!=2 or periods.shape[0]!=b or not periods.shape[1] or clean.shape!=periods.shape:
        raise ValueError('Expected aligned AL arrays and a matching array of channel flags')
    if not (np.isfinite(a[:,:4]).all() and np.isfinite(Y).all() and np.isfinite(periods).all()
        and (a[:,3]>0).all() and (np.diff(a[:,0])>=0).all() and np.ptp(a[:,0])>0
        and ((clean==0)|(clean==1)).all()
        and (periods>=7.).all() and (periods<=6500.).all()):
        raise ValueError('Invalid observations or candidate periods')
    K=periods.shape[1]
    ans=np.empty((b,K,len(FIELDS)))
    code=build()(n,b,K,a,Y,periods,clean,ans)
    if code or not np.isfinite(ans).all():raise ArithmeticError(f'Local orbit fit failed (status {code})')
    return dict(zip(FIELDS,ans.transpose(2,0,1)))
if __name__=='__main__':build();print('Keplerian search ready')
