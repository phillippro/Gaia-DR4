"""Fast evaluation of the unchanged row splines on long GRAVITY visits."""
from pathlib import Path
import ctypes as ct
import numpy as np
import os
from functools import lru_cache
LIB=Path(__file__).with_name('spline_kernel.so')
def enabled(n):
    mode=os.environ.get('BD_UV','auto')
    if mode=='slow':return False
    if mode=='fast':return True
    assert mode=='auto'
    return n>=350 and LIB.is_file()
@lru_cache(None)
def routine():
    f=ct.CDLL(str(LIB)).terms_uv
    f.argtypes=[ct.c_int]*3+[ct.c_void_p]*7+[ct.c_int,ct.c_void_p]
    f.restype=ct.c_int
    return f
class Kernel:
    def __init__(self,s):
        self.call=routine()
        self.nr=len(s.r)
        # Keep references to the numpy buffers for the lifetime of the kernel.
        self.buf=[r.curve for r in s.r]
        for q in self.buf:
            assert q.x.dtype==np.float64 and q.c.dtype==np.complex128
            assert q.c.flags.c_contiguous and q.x.flags.c_contiguous
            assert q.c.shape==(4,len(q.x)-1,3)
        self.u=np.array([(*r.uv,float(r.factored)) for r in s.r],dtype='d')
        self.c=np.array([q.c.ctypes.data for q in self.buf],np.uintp)
        self.x=np.array([q.x.ctypes.data for q in self.buf],np.uintp)
        self.n=np.array([len(q.x)-1 for q in self.buf],np.int32)
        self.g=np.ascontiguousarray(s.groups,np.int32)
        self.ng=len(s.labels)
    def values(self,points,groups=None,weights=None):
        pos=np.ascontiguousarray(points,dtype='d')
        assert pos.shape[-1]==2
        size=pos.size//2
        if groups is None:ng=self.nr;g=None
        elif isinstance(groups,str) and groups=='main':ng=self.ng;g=self.g
        else:
            g=np.ascontiguousarray(groups,dtype=np.int32)
            assert g.shape==(self.nr,) and min(g)>=0
            ng=int(g.max())+1
        if weights is None:w=None;m=1
        else:
            w=np.ascontiguousarray(weights,dtype='d')
            assert w.ndim in (1,2) and w.shape[-1]==self.nr
            m=w.size//self.nr
            assert m==1 or pos.shape[0]==m
        z=np.zeros((ng,2)+pos.shape[:-1])
        err=self.call(self.nr,size,ng,self.u.ctypes.data,self.x.ctypes.data,self.c.ctypes.data,
               self.n.ctypes.data,None if g is None else g.ctypes.data,pos.ctypes.data,
               None if w is None else w.ctypes.data,m,z.ctypes.data)
        if err:raise ArithmeticError(('spline kernel',err))
        return z

