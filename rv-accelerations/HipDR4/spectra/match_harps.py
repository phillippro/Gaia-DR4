from pathlib import Path
import pandas as pd,numpy as np
p=Path(__file__).parent
v=pd.read_csv(p/'harps.tsv',sep='\t',comment='#',dtype=str).iloc[2:].copy()
v['Name']=v.Name.str.strip()
h=pd.read_csv(p.parent/'knownbin/known.csv',usecols=['source_id','hip','hd','hd_nonunique'])
v['hd']=pd.to_numeric(v.Name.str.extract(r'^HD[ ]*0*(\d+)$',expand=False),errors='coerce')
v=v.merge(h[h.hd.notna()&~h.hd_nonunique],on='hd')
for k in ['BJD','DRVmlcnzp','e_DRVmlcnzp','Flag']:v[k]=pd.to_numeric(v[k],errors='coerce')
v=v[v.DRVmlcnzp.notna()&v.e_DRVmlcnzp.gt(0)&v.Flag.eq(0)].rename(columns={'DRVmlcnzp':'RV','e_DRVmlcnzp':'e_RV'})
v.to_csv(p/'harps_matches.csv',index=False)
print(len(v),v.hip.nunique())
