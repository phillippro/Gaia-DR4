from pathlib import Path
import pandas as pd,numpy as np,pyarrow.parquet as pq,os
cache=Path(os.environ['K2A0_NSS_CACHE'])
s=pd.read_csv('input/sample.csv')
m=pd.read_csv('input/catalog.csv')
j=m.merge(s,on='source_id',validate='1:1')
for col in 'period period2 eccentricity eccentricity2 t_periastron t_periastron2 parallax astrometric_jitter'.split():
 dd=abs(j[col+'_x']-j[col+'_y'])
 print(col,dd.max());assert np.allclose(j[col+'_x'],j[col+'_y'],atol=1.e-7,rtol=1.e-6)
ids=set(s.source_id)
for base in ['NssMultipleOrbits','NssTwoBodyOrbit','NssMasses']:
 parts=[]
 for tab in [base,base+'Supp']:
    files=sorted((cache/tab).glob('*.parquet'))
    assert files
    print(tab,len(files))
    for f in files:
        pf=pq.ParquetFile(f)
        src=pf.read(['source_id'],use_threads=False)['source_id'].to_numpy()
        mask=np.isin(src,s.source_id.values)
        if not mask.any():continue
        fields=[c for c in 'source_id solution_type subtype period period2 period_error period2_error eccentricity eccentricity2 m1 m1_lower m1_upper m2 fluxratio m1_ref'.split() if c in pf.schema_arrow.names]
        z=pf.read(fields,use_threads=False).to_pandas().loc[mask]
        parts.append(z.assign(archive=tab))
 df=pd.concat(parts,ignore_index=True) if parts else pd.DataFrame(columns=['source_id'])
 print(base,'matches',len(df),df.source_id.nunique())
 df.to_csv('output/'+base+'.csv',index=False)
 if 'm1' in df:print(df.m1.describe())
