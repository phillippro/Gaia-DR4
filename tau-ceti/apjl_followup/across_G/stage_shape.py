"""Prepare a catalog-level control independent of the previously requested epoch files."""
from pathlib import Path
from geometry import read
import pandas as pd,numpy as np,hashlib,json
p=Path('..');log={}
a=read(p/'magnitude_extension/data/sky_directions.tsv')
t=[]
for name in ['oa_m','two_s']:
 f=p/'raw'/(name+'.csv')
 log[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
 u=pd.read_csv(f,dtype={'source_id':str},float_precision='round_trip')
 u=u[(u.period>=210)&(u.period<510)&(u.solution_type=='OrbitalAlternative')]
 t.append(u[['source_id','inclination','flags','gof','ruwe','rv_used']])
b=pd.concat(t,ignore_index=True)
assert len(b)==len(a)==19569 and set(b.source_id)==set(a.source_id)
z=a.merge(b,on='source_id',validate='1:1')
z.drop(columns=['S_512']).to_csv('inputs/parent_catalog.tsv.gz',sep='\t',index=False,float_format='%.17g',compression={'method':'gzip','compresslevel':4,'mtime':0})
Path('inputs/parent_shape.json').write_text(json.dumps(log,indent=2)+'\n')
print(z[['semi_major_axis','inclination','ecl_lat','G']].describe().round(2))
ratio=(z.b_thiele_innes*z.f_thiele_innes-z.a_thiele_innes*z.g_thiele_innes)/z.semi_major_axis**2
print((ratio+np.cos(np.radians(z.inclination))).abs().describe())
print('Missing axis',ratio.isna().sum())
