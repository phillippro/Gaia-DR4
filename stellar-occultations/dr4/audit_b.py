"""Post-prediction association to all published SSO data for route B."""
import pandas as pd, numpy as np
b=pd.read_csv('backscan.csv')
r=pd.read_csv('b_rank.csv')
s=pd.read_csv('sso_b.csv').drop_duplicates('observation_id')
assert len(s)<50000 and set(s.number_mp)==set(b.number_mp)
print(s.groupby('number_mp').transit_id.nunique().to_dict())
b['linked_transit']=''
b['offset_s']=np.nan
for n,ss in s.groupby('number_mp'):
    st=ss.groupby('transit_id').epoch.mean().sort_values()
    for j,t in b[b.number_mp==n].epoch.items():
        dt=(st-t)*86400
        if abs(dt).min()<60:
            b.loc[j,'linked_transit']=str(dt.abs().idxmin())
            b.loc[j,'offset_s']=dt.loc[dt.abs().idxmin()]
print(b.offset_s.describe(), 'other windows',b.offset_s.isna().sum(),'SSO unique',s.transit_id.nunique())
b.to_csv('b_windows.csv',index=False)
t=r.join(b[['linked_transit','offset_s']],on='idx')
print('unlinked pairs',t.offset_s.isna().sum(),t[t.offset_s.isna()].idx.nunique())
print(t[['number_mp','star','near','tc','linked_transit','offset_s']].head(10))
t.to_csv('b_pairs.csv',index=False)
print(s[(s.number_mp==10)&(abs(s.epoch-2634.037952)<0.001)].to_string(index=False))
