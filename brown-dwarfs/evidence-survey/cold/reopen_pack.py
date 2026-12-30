"""Keep the nonredundant time series for the all-sky control fit."""
from select_list import *
import numpy as np,sys
R=P/'ffi'/'reopen'
def pack(s):
    with np.load(R/f'all_{s}.npz')as d:
        v=d['data']
        pos=d['models'].tolist()
        i=pos.index('near')
        y=np.column_stack([v[:,i]]+[v[:,pos.index(k),:][:,[1,3]]for k in ('both','small','curve')])
        assert y.shape==(len(d['t']),11)
        Z=d['z'];q=d['diagnostics']
        assert int(d['nx'])==12
        x=np.column_stack([Z[:,:11],Z[:,-12:]])
        # The first five basis functions are the image derivatives.
        # The subsequent six are the degree-two sky polynomial.
        assert np.isfinite(x).all() and np.isfinite(y).all()
        z=np.column_stack([q[:,:2],q[:,4],d['errors'][:,-1]])
        info={k:d[k]for k in ('t','dt','original','quiet')}
        np.savez_compressed(R/f'use_{s}.npz',**info,X=x,Y=y,monitor=z)
        print(s,len(y),np.median(z,axis=0))
if __name__=='__main__':
    for s in sys.argv[1:]:pack(s)
