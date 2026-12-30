"""Tabulate the optical posterior mean, with a direct interpolation check."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'wide'))
from analysis import get,track,save,EPOCH
from scipy.interpolate import CubicSpline
import numpy as np
root=Path(__file__).resolve().parent/'field'
def tabulate():
    obj,w,p,rep,meta=get('al189','base',4)
    ix=np.flatnonzero(w>1e-13)
    assert abs(w[ix].sum()-1)<1e-7
    w=w[ix]/w[ix].sum()*p['lightG'][ix]
    def mean(t):
        xy=[]
        for i in range(0,len(t),16):
            x,y,_=track(p,t[i:i+16]-EPOCH,'B',ix)
            xy.append(np.column_stack([w@x,w@y]))
        return np.concatenate(xy,axis=0)
    t=np.arange(1550.,3870.,2.)
    q=mean(t)
    v=np.random.default_rng(567).uniform(t[0],t[-1],160)
    error=np.max(np.abs(CubicSpline(t,q)(v)-mean(v)))
    assert error<1.e-4
    print(meta,'n',len(ix),'interpolation error',error)
    save(root/'posterior_grid.csv',[dict(day=d,east=x,north=y,error=error) for d,(x,y) in zip(t,q)])
if __name__=='__main__':tabulate()
