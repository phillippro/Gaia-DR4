from fetch import targets
from aip import run
from pathlib import Path
import pandas as pd
p=targets()
idx=p.loc[p.n_sb2>0,'source_id']
cols='source_id transit_id obs_time_rv rv_assumed_sb2 radial_velocity_primary radial_velocity_primary_error rv_validity_flag_primary radial_velocity_secondary radial_velocity_secondary_error rv_validity_flag_secondary rv_single_validity_flag'.split()
q='SELECT TOP 400001 '+','.join(cols)+' FROM gaiadr4.rvs_epoch_parameters_double WHERE source_id IN ('+','.join(idx.astype(str))+')'
assert run(q,'double.parquet')
d=pd.read_parquet('double.parquet')
assert not d.duplicated(['source_id','transit_id']).any()
ok=d.rv_validity_flag_primary & d.rv_validity_flag_secondary & d.obs_time_rv.notna() & d.radial_velocity_primary.notna() & (d.radial_velocity_primary_error>0) & d.radial_velocity_secondary.notna() & (d.radial_velocity_secondary_error>0)
assert p.n_sb2.eq(p.source_id.map(d[ok].groupby('source_id').size()).fillna(0)).all()
print('Double',len(d),d.source_id.nunique(),'both valid',ok.sum())
