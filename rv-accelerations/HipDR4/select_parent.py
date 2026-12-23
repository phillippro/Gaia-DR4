import pandas as pd, pyarrow.parquet as pq
x=pq.read_table('prev/DR4_Acceleration_Xmatch.parquet',filters=[('retained','=',True),('hip_ok','=',True)]).to_pandas()
x=x[x.n_gaia.gt(0)|x.lam_n.gt(0)|(x.ap_n.gt(0)&x.ap_ambiguous.eq(False))].sort_values('source_id')
assert len(x)==x.hip.nunique()==x.source_id.nunique()==10307
x.to_csv('parent.csv',index=False)
print(len(x),x.n_gaia.sum(),x.n_gaia.max())
