from delivery import *
import csv,io,gzip
ids=[r['source_id'] for r in csv.DictReader(open('input/K2A0_1102.csv'))][int(os.environ['SIDE'])::2]
cols='source_id,transit_id,obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_assumed_sb2'
q='SELECT '+cols+' FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ('+','.join(ids)+')'
def execute():
  joburl=job(AIP+'tap/async',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=300000),Path('raw/vel.tap'))
  blob=read(joburl+'/results/result',timeout=600)
  if blob.startswith(b'\x1f\x8b'):blob=gzip.decompress(blob)
  print('First characters',blob[:255],len(blob),time.ctime())
  rows=list(csv.DictReader(io.StringIO(blob.decode())))
  assert 0<len(rows)<300000 and all(str(d['source_id']) in ids for d in rows)
  print('RVS',len(rows),len(set(d['source_id'] for d in rows)))
  Path('raw/vel.tmp').write_bytes(blob)
  Path('raw/vel.tmp').replace('raw/vel.csv')
try:execute()
except Exception as e:
 if hasattr(e,'read'):print(e.read(1200))
 raise
