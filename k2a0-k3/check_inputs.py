from pathlib import Path
import numpy as np
for name,N in [('al.dat',116),('rv.dat',64)]:
 x=np.loadtxt(name)
 assert len(x)==N and np.isfinite(x).all() and min(x[:,2 if N==64 else 3])>0
from model import likelihood,q0
assert np.isfinite(likelihood(q0[None])).all()
