"""Extract compact input from the original OpenOrbit validation package."""
from pathlib import Path
import os,json
import numpy as np
root=Path(__file__).resolve().parent; os.chdir(root)
data={}
for sample in ('N','BH'):
    d=json.loads((root.parent.parent/'refits'/(sample+'.json')).read_text())
    for sid,r in d.items():
        ep=r['epochs']; a=np.column_stack([ep[c] for c in ('t_ast_yr','psi','plx_factor','ast_err','ast_obs')])
        # calibrated AL uncertainty; no fit parameter or NSS/OO label retained
        a[:,3]*=r['fit']['k']
        assert np.isfinite(a).all() and np.all(a[:,3]>0)
        data[sid]=a
assert len(data)==37
np.savez_compressed('cadences.npz',**data)
print(len(data),sum(len(a) for a in data.values()))
