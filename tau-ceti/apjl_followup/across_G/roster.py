"""Recover the ordered TAP frame with split queries under time limits."""
from queries import *
from select_new import read
cols='g.source_id,g.random_index,g.phot_g_mean_mag,g.bp_rp,g.ecl_lat,g.ecl_lon,g.parallax,g.radial_velocity,g.ruwe,g.astrometric_n_good_obs_al,f.has_epoch_astrometry'
def candidate(l,h,r,c):
 if l==7:
  rows=read(Path('raw/pool_07.csv'))
 else:
  files=sorted(Path('raw').glob(f'lite{l}*.csv')) if l!=1 else []
  if not files:return []
  rows=[x for file in files for x in read(file)]
 seen={}
 for x in rows:
  if not x['phot_g_mean_mag']:continue
  if l<=float(x['phot_g_mean_mag'])<h and r<int(x['random_index'])<c:
   seen[x['source_id']]=x
 return sorted(seen.values(),key=lambda x:int(x['random_index']))
def make():
 jobs={};missing=[]
 for l,h,r,c in bins:
  rows=candidate(l,h,r,c)
  print(l,'pool',len(rows))
  if len(rows)<120:continue
  first=rows[:min(144,len(rows))]
  if l==7:
   first=rows[:135]
   flags={x['source_id']:x['has_epoch_astrometry'].lower() for x in read(Path('raw/flags_07.csv'))}
   x={a['source_id']:dict(a,has_epoch_astrometry=flags[a['source_id']]) for a in first}
  else:
   sql='SELECT '+cols+' FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE g.source_id IN ('+','.join(a['source_id'] for a in first)+')'
   job='meta'+str(l)
   jobs[job]=tap(sql)
   path=Path('raw')/(job+'.csv')
   if not path.is_file():continue
   x={a['source_id']:a for a in read(path)}
  assert set(x)<={a['source_id'] for a in first}
  out=[]
  for v in first:
   if v['source_id'] not in x:
    missing.append(v['source_id']);continue
   a=x[v['source_id']]
   assert a['random_index']==v['random_index'] and abs(float(a['phot_g_mean_mag'])-float(v['phot_g_mean_mag']))<1e-5
   if a['has_epoch_astrometry'].lower()=='true':out.append(a)
  print('eligible',len(out))
  assert len(out)>=120
  with open('raw/catalog_%02d.csv'%l,'w') as f:
   w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n');w.writeheader();w.writerows(out[:120])
 if missing:jobs['missing']=tap('SELECT source_id,has_epoch_astrometry FROM gaiadr4.all_source_flags WHERE source_id IN ('+','.join(missing)+')')
 Path('inputs/metadata.json').write_text(json.dumps(jobs,indent=2)+'\n')
if __name__=='__main__':make()
