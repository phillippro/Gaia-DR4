import os, pandas as pd,numpy as np,pyarrow.parquet as pq
from pathlib import Path
cache=Path(os.environ['K2A0_NSS_CACHE'])
x=pd.read_csv('input/K2A0_1102.csv')
assert len(x)==x.source_id.nunique()==1102
cols="source_id period period2 eccentricity eccentricity2 t_periastron t_periastron2 parallax astrometric_jitter gof solution_type".split()
cats=[]
for tab in ['NssMultipleOrbits','NssMultipleOrbitsSupp']:
 files=sorted((cache/tab).glob('*.parquet'))
 print(tab,len(files))
 assert len(files)>0
 names=pq.ParquetFile(files[0]).schema.names
 print(names[:55])
 tables=[]
 for f in files:
    q=pq.ParquetFile(f).read(columns=cols,use_threads=False).to_pandas()
    q=q.loc[(q.solution_type=='OrbitalAlternativeMultiple') & q.source_id.isin(x.source_id)]
    if len(q): tables.append(q)
 t=pd.concat(tables);t['catalog']=tab
 print(tab,len(t));cats.append(t)
d=pd.concat(cats)
d.to_csv('work/catalog_all.csv',index=False)
d=d.merge(x[['source_id','P1','P2','plx']],on='source_id',validate='m:1')
print('matched',d.source_id.nunique(),len(d))
err=np.abs(np.log(d.P1/d.period))+np.abs(np.log(d.P2/d.period2))
print('period diff',err.describe())
d=d.assign(err=err).sort_values('err').drop_duplicates('source_id')
assert len(d)==1102
d.to_csv('input/catalog.csv',index=False)
print('missing',d.isna().sum())
