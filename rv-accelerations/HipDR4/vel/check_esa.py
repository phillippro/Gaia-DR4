"""Cross-check a deterministic sample of Hipparcos stars via the ESA DR4 DataLink service."""
from pathlib import Path
import pandas as pd,numpy as np,time,io,requests,zipfile
def get_epochs(ids):
 url='https://gea.esac.esa.int/data-server/data'
 args=dict(REQUEST='DOWNLOAD',DATA_STRUCTURE='DATAMODEL_GAIA',RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE',RELEASE='Gaia DR4',ID=','.join(map(str,ids)),FORMAT='csv',USE_ZIP='true')
 r=requests.get(url,params=args,timeout=(50,590))
 r.raise_for_status()
 buf=io.BytesIO(r.content)
 if zipfile.is_zipfile(buf):
  with zipfile.ZipFile(buf) as z: rows=pd.concat([pd.read_csv(z.open(f)) for f in z.namelist() if f.lower().endswith('.csv')])
 else: buf.seek(0); rows=pd.read_csv(buf)
 assert set(rows.source_id)==set(ids)
 return rows
if __name__=='__main__':
 f=Path('esa_probe.csv')
 if f.exists():d=pd.read_csv(f)
 else:
  p=pd.read_csv('../parent.csv',dtype={'source_id':'int64'}).sort_values('source_id').iloc[:7200]
  s=p[(p.n_gaia>=10)].sample(15,random_state=2633)
  d=get_epochs(s.source_id)
  d.to_csv(f,index=False)
 r=pd.read_parquet(sorted(Path('gaia').glob('rvs*.parquet')))
 r=r[r.source_id.isin(d.source_id)]
 s=r.groupby('source_id').rv_validity_flag.agg(['sum','size']).reset_index()
 d=d.merge(r,how='outer',on=['source_id','transit_id'],validate='one_to_one',indicator=True)
 assert d['_merge'].eq('both').all()
 for field in ['radial_velocity','radial_velocity_error','obs_time_rv','rv_validity_flag','rv_invalid_reason','outlier_status','emission_lines','rv_assumed_sb2']:
  x=d[field+'_x'];y=d[field+'_y']
  assert np.allclose(x,y,equal_nan=True,rtol=0,atol={'obs_time_rv':1e-8,'radial_velocity':1e-5,'radial_velocity_error':1e-5}.get(field,0)),field
 print('ESA via DataLink and AIP agree for',len(s),'stars',len(d),'transits',int(d.rv_validity_flag_x.sum()),'valid')
 s.to_csv('esa_check.csv',index=False)
