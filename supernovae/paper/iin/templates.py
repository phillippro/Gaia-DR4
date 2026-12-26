"""Simulate observed F_lambda bases and remove catalogue offsets before linear fits."""
import numpy as np
import pandas as pd
import gaiaxpy
from gaiaxpy.input_reader.input_correction import prepare_corrections,correct_coefficients

w=np.arange(300.,1201.)
basis={}
for name,nodes in dict(base=[300,550,640,700,755,820,880,960,1040,1200],
                        tight=[300,550,650,690,730,775,820,860,900,965,1050,1200],
                        wide=[300,540,630,715,800,875,960,1050,1200]).items():
    for j,c in enumerate(nodes):
        basis[name+str(c)]=np.interp(w,nodes,np.eye(len(nodes))[j])
for z in (.0168,.0067):
    for s in (2.,4.,8.):
        for delta in (-15,-3,0,3,15):
            v=np.exp(-.5*((w-(656.46*(1+z)+delta))/s)**2)
            basis[f'{z}_{s}_{delta}']=v/v.sum()
f=pd.DataFrame(dict(source_id=np.arange(1,len(basis)+1),flux=list(np.array(list(basis.values()))*1.e-17)))
m,_=gaiaxpy.simulate(f,w,save_file=False,disable_info=True)
assert list(m.source_id)==list(f.source_id)
c=prepare_corrections()
b={k:correct_coefficients(x,c['rp'],'rp') for k,x in zip(basis,m.rp_coefficients)}
assert np.isfinite(list(b.values())).all()
np.savez('inputs/bases.npz',**b)
