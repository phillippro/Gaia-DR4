"""Optional overlap cross-check against previous Gaia DR4 AIP RV downloads."""
import pandas as pd
from pathlib import Path
keys=['source_id','transit_id']
old=pd.read_parquet([Path('../prevcode/rv/'+f+'.parquet') for f in ['pilot','blind','sbseries','XL0','XL1']]).drop_duplicates()
assert not old.duplicated(keys).any()
new=pd.read_parquet(sorted(Path('gaia').glob('rvs*.parquet')))
def overlap(a,b):return a[a.source_id.isin(b.source_id)].set_index(keys).sort_index().sort_index(axis=1)
a,b=overlap(old,new),overlap(new,old)
pd.testing.assert_frame_equal(a,b,check_exact=True)
print(len(a),len(a.index.levels[0]),'agree on all fields')
a.groupby('source_id').rv_validity_flag.agg(['sum','size']).to_csv('prior_check.csv')
