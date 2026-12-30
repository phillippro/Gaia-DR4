"""Validate the fixed K2A0 sample and construct scan calibration from independent stars."""
import pandas as pd,numpy as np,zipfile
from pathlib import Path
x=pd.read_csv('input/K2A0_1102.csv')
cat=pd.concat([pd.read_csv('input/'+i+'.csv').assign(origin=i) for i in ['main','supp']])
assert x.source_id.is_unique and cat.source_id.is_unique and len(x)==1102 and set(x.source_id)==set(cat.source_id)
x=x.merge(cat,on='source_id',validate='1:1',sort=False)
assert np.allclose(x.period,x.P1,rtol=1.e-9) and np.allclose(x.period2,x.P2,rtol=1.e-9) and np.allclose(x.plx,x.parallax,rtol=1.e-9)
print(x[['period','period2','eccentricity','eccentricity2','n','phot_g_mean_mag','bp_rp','astrometric_jitter']].describe())
x['side']=np.arange(len(x))%2
x.to_csv('input/sample.csv',index=False)
print(x.groupby('side').agg(total=('n','size'),visits=('n','sum'),converged=('converged','sum')))
import sys
if len(sys.argv)==1:
 print('Reusing frozen input/controls.csv. To derive it again pass Gaia_AL_Controls.zip.')
 sys.exit(0)
with zipfile.ZipFile(sys.argv[1]) as z:
 import io,hashlib
 raw=b''.join(z.read(f) for f in sorted(z.namelist()) if f.startswith('controls/inputs/part'))
 assert hashlib.sha256(raw).hexdigest()==z.read('controls/controls.sha256').decode().split()[0]
 v=pd.read_parquet(io.BytesIO(raw))
 assert len(v)==24417 and v.source_id.nunique()==301
 c=pd.read_csv(z.open('controls/freeze.csv'))
assert not v.duplicated(['source_id','transit_id']).any()
def fit(df):
 a=df.psi.values;t=(df.tb.values-2739.375)/365.25
 s=np.sin(a);m=np.cos(a)
 D=np.column_stack([s,m,t*s,t*m,df.pf.values]+[f(k*a) for k in (3,5,4,6) for f in (np.sin,np.cos)])
 b,_,r,_=np.linalg.lstsq(D,df.y.values,rcond=None)
 return [len(t),r,np.sqrt(np.mean((df.y.values-D@b)**2)),df.gate.mode().iat[0],*b[-4:]]
q=pd.DataFrame([[i]+fit(df) for i,df in v.groupby('source_id')],columns='source_id n rank rms gate s4 c4 s6 c6'.split()).merge(c[['source_id','G','c']],on='source_id',validate='1:1')
q=q[~q.source_id.isin(x.source_id)&(q.n>=40)&(q['rank']==13)&np.isfinite(q.G+q.c+q.rms)]
print(q.groupby('gate').rms.describe())
assert len(q)>250
q.to_csv('input/controls.csv',index=False)
