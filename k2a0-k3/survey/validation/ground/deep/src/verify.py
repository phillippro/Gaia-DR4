from pathlib import Path
import sys,pandas as pd,numpy as np,json
sys.path.insert(0,str(Path('../../../../field-test/scripts').resolve()))
from controls import reduce
d=pd.read_csv('raw/alsix.zip',dtype={'source_id':str})
z=reduce(d)
v=pd.read_csv('raw/al.csv',dtype={'source_id':str})
z=z.set_index('transit_id').sort_index();v=v.set_index('transit_id').sort_index()
print(len(z),len(v),len(z.index.intersection(v.index)))
assert z.index.equals(v.index) and (z.source_id==v.source_id).all()
print([(q,max(abs(z[q]-v[q]))) for q in ('t','y','se','pf','nccd')])
assert np.allclose(z.y,v.y,atol=1.e-6,rtol=0)
d.groupby('source_id')[['ra0','dec0']].first().to_csv('raw/reference.csv')
print(d.groupby('source_id')[['ra0','dec0']].nunique())
u=pd.read_csv('raw/pair.csv').sort_values('transit_id');b=pd.read_csv('raw/sb2.csv').sort_values('transit_id')
assert np.array_equal(u.transit_id,b.transit_id)
print('SB2 max',max(np.max(abs(u[q].values-b[q].values)) for q in ['radial_velocity_primary','radial_velocity_secondary']))
assert np.allclose(u.radial_velocity_primary,b.radial_velocity_primary) and np.allclose(u.radial_velocity_secondary,b.radial_velocity_secondary)
