"""Validate AIP data against the independent ESA extraction from the K3 study."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
sid=1310908754150989824
z={}
for label,df,fn,fields in [
    ('al',pd.read_pickle('work/pilot.pkl'),'target.csv',['t','a','pf','se','y','nccd']),
    ('rvs',pd.read_csv('raw/vel.csv'),'rv_meta.csv',['obs_time_rv','radial_velocity','radial_velocity_error','rv_validity_flag','rv_assumed_sb2'])]:
 v=df.loc[df.source_id==sid].set_index('transit_id').sort_index()
 path=Path('input')/fn
 if not path.exists():path=Path('../field-test/results/target.csv' if label=='al' else '../nbody/alias/rv_meta.csv')
 q=pd.read_csv(path).rename(columns={'ang':'a'}).set_index('transit_id').sort_index()
 assert q.index.is_unique and q.index.equals(v.index)
 z[label]={'n':len(v)}
 for name in fields:
    u=v[name].astype(float).values
    w=q[name].astype(float).values
    assert np.isfinite(u).tolist()==np.isfinite(w).tolist()
    z[label][name]=float(np.nanmax(abs(u-w)))
    print(label,name,z[label][name],len(v))
    assert np.allclose(u,w,rtol=1e-6,atol=1.e-6,equal_nan=True)
Path('output/crosscheck.json').write_text(json.dumps(z,indent=2))
