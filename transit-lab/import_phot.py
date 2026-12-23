"""Extract field-of-view data from archived DR4 DataLink and Gaia@AIP VOTables."""
import pandas as pd,numpy as np,zipfile,io,re,sys,warnings,gzip,tarfile
from astropy.table import Table
from pathlib import Path
from astropy import units
warnings.simplefilter('ignore',units.UnitsWarning)
bands=['g','bp','rp']
num=['g_n_obs','transit_proc_flags','transit_acq_flags']+[b+'_'+k for b in bands for k in ['obs_time','flux','flux_error','mag']]
def loadvo(raw):
 t=Table.read(io.BytesIO(raw),format='votable',use_names_over_ids=True)
 d=pd.DataFrame({c:np.ma.asarray(t[c],float).filled(np.nan) for c in num})
 d['source_id']=np.asarray(t['source_id'],dtype=np.int64).astype(str) if 'source_id' in t.colnames else re.search(b'name="source_id"[^>]+value="(\\d+)"',raw).group(1).decode()
 d['transit_id']=np.asarray(t['transit_id'],dtype=np.int64).astype(str)
 d['phot_ccd_proc_flags']=[','.join(map(str,map(int,row))) for row in t['phot_ccd_proc_flags']]
 return d
def ingest(raw):
 if raw[:2]==b'PK':
  z=zipfile.ZipFile(io.BytesIO(raw));return pd.concat([ingest(z.read(n)) for n in z.namelist() if not n.endswith('/') and not n.endswith('.txt')],ignore_index=True)
 if raw[:2]==b'\x1f\x8b':return ingest(gzip.decompress(raw))
 if raw[257:262]==b'ustar':
  z=tarfile.open(fileobj=io.BytesIO(raw));return pd.concat([ingest(z.extractfile(n).read()) for n in z if n.isfile() and not n.name.endswith('.txt')],ignore_index=True)
 if raw.lstrip().startswith(b'<?xml'):return loadvo(raw)
 d=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str,'transit_id':str})
 d['phot_ccd_proc_flags']=d.phot_ccd_proc_flags.str.replace(r'[()\[\] ]','',regex=True)
 return d[['source_id','transit_id','phot_ccd_proc_flags']+num]
def collect(files,origin):
 rows=[]
 for f in files:
  x=ingest(Path(f).read_bytes());x['provider']=origin;rows.append(x)
 y=pd.concat(rows,ignore_index=True)
 print(origin,len(y),y.source_id.nunique());return y
if __name__=='__main__':
 rows=[]
 if '--base' in sys.argv:
  base=Path('../Gaia_DR4_Transit_Recovery')
  paths=list((base/'data').glob('mono*.zip'))+[base/'data/duo.zip',base/'tess/data/EPOCH_PHOTOMETRY.zip']+list((base/'additional').glob('phot*.zip'))+list((base/'salinas/epoch').glob('phot*.zip'))
  y=collect(paths,'ESA');y.to_csv('cache/esa.csv.gz',index=False)
  print('Missing hosts',set(pd.read_csv(base/'Gaia_DR4_Targets.csv').gaia_dr4_id.str[9:])-set(y.source_id))
 else:
  rows.append(pd.read_csv('cache/esa.csv.gz',dtype={'source_id':str,'transit_id':str}))
  if len(sys.argv)>1:rows.append(collect([f for f in sys.argv[1:] if f.endswith('.dat')],'AIP'))
  if any(f.endswith('.csv') for f in sys.argv[1:]):rows.append(collect([f for f in sys.argv[1:] if f.endswith('.csv')],'ESA-csv'))
  z=pd.concat(rows,ignore_index=True)
  dup=z[z.duplicated(['source_id','transit_id'],keep=False)]
  if len(dup):
   a=dup[dup.provider=='ESA'].merge(dup[dup.provider=='AIP'],on=['source_id','transit_id'])
   for f in ['g_flux','g_obs_time','g_flux_error','bp_flux','rp_flux','g_n_obs','transit_proc_flags']:
    assert np.allclose(a[f+'_x'],a[f+'_y'],rtol=2e-7,atol=1e-8,equal_nan=True),f
   print('independent checks',a.source_id.nunique(),len(a))
  z=z.drop_duplicates(['source_id','transit_id'])
  keys=pd.read_csv('data/signals.csv',dtype={'gaia_dr4':str}).gaia_dr4.str[9:].dropna().unique()
  z=z[z.source_id.isin(keys)].sort_values(['source_id','g_obs_time'])
  print('all',len(z),z.source_id.nunique(),'missing ids',len(set(keys)-set(z.source_id)))
  z.to_csv('src/visits.csv.gz',index=False)
