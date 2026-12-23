from pathlib import Path
import pandas as pd,numpy as np
p=Path(__file__).parent
v=pd.read_csv(p/'hires.tsv',sep='\t',comment='#',dtype=str).iloc[2:].copy()
v['Name']=v.Name.str.strip()
h=pd.read_csv(p.parent/'knownbin/known.csv',usecols=['source_id','hip','hd','hd_nonunique'])
v['hd']=pd.to_numeric(v.Name.str.extract(r'^HD0*(\d+)$',expand=False),errors='coerce')
v=v.merge(h[h.hd.notna()&~h.hd_nonunique],on='hd')
for k in ['BJD','RV','e_RV']:v[k]=pd.to_numeric(v[k],errors='coerce')
v=v[v.RV.notna()&v.e_RV.gt(0)]
v.to_csv(p/'hires_matches.csv',index=False)
print(v.groupby('hip').agg(HD=('hd','first'),N=('BJD','size'),span=('BJD',lambda t:round(np.ptp(t)/365.25,1)),rms=('RV','std')).round(2).to_string())
