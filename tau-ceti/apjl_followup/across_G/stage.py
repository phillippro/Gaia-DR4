"""Export prior visit geometry and reference samples for a standalone replay."""
import pandas as pd,numpy as np,hashlib,json,shutil
from pathlib import Path
from queries import bins
prior=Path('..')
ext=prior/'magnitude_extension/data'
log={}
def read(p):
 log[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
 return pd.read_table(p,dtype={'source_id':str,'transit_id':str},float_precision='round_trip')
def save(t,name):
 t.to_csv('inputs/'+name+'.tsv',sep='\t',index=False,float_format='%.17g')
def export():
 o=prior/'out'
 frame=read(o/'field_coverage.tsv')
 bright=read(o/'field_measurements.tsv').query('method=="median"')
 bright=bright[['source_id','offset']].merge(frame[['source_id','G','ruwe','lon','lat']],on='source_id',validate='1:1')
 faint=read(ext/'field_stars.tsv').query('status=="ok"').rename(columns={'median_offset':'offset'})
 faint=faint[['source_id','offset','G']].merge(read(ext/'field_roster.tsv')[['source_id','ruwe','ecl_lon','ecl_lat']].rename(columns={'ecl_lon':'lon','ecl_lat':'lat'}),on='source_id',validate='1:1')
 assert len(bright)==471 and len(faint)==451
 ref=pd.concat([bright,faint],ignore_index=True)
 assert ref.source_id.is_unique
 save(ref,'earlier_fields')
 check=read(o/'orientation.tsv')
 sky=read(ext/'sky_directions.tsv')
 assert sky.source_id.is_unique
 a=check[['source_id','G','cos_minus','strict_sample','external']].rename(columns={'cos_minus':'C'}).merge(sky.drop(columns='G'),on='source_id',validate='1:1')
 b=read(ext/'orbit_stars.tsv')[['source_id','C']].merge(sky,on='source_id',validate='1:1')
 assert len(a)==147 and len(b)==576
 a['sample']='bright OA';b['sample']='earlier faint OA'
 cat=pd.concat([a,b],ignore_index=True)
 assert cat.source_id.is_unique
 save(cat,'published')
 keys=['source_id','transit_id','year_offset','east','north','mu_e','mu_n','pf','group','fov','median','weighted']
 v=pd.concat([read(o/'scans.tsv')[keys],read(ext/'orbit_visits.tsv')[keys]],ignore_index=True)
 v=v[v.source_id.isin(cat.source_id)]
 assert set(v.source_id)==set(cat.source_id)
 assert not v.duplicated(['source_id','transit_id']).any()
 v.to_csv('inputs/published_visits.tsv.gz',sep='\t',index=False,float_format='%.17g',compression={'method':'gzip','compresslevel':4,'mtime':0})
 taken=set()
 for p in [o/'epoch_provenance.tsv',ext/'field_roster.tsv',ext/'sample.tsv']+[prior/('mechanism/data/'+name+'.tsv') for name in ['stars','fresh_fits','reserve_fits','previous_fits']]:
  taken.update(read(p).source_id)
 Path('inputs/previous_ids.txt').write_text('\n'.join(sorted(taken))+'\n')
 for p in [o/'field_frame.tsv',prior/'raw/bright6.csv',prior/'raw/rvflags.csv',prior/'magnitude_extension/raw/pool6_candidates.csv',prior/'../independent_validation/epoch/data.py',prior/'orbit_check.py',prior/'mechanism/paper/Letter.tex']:
  log[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
 Path('inputs/parent_files.json').write_text(json.dumps(log,indent=2)+'\n')
 print('Earlier fields, orbits, visits, excluded IDs',len(ref),len(cat),len(v),len(taken))
if __name__=='__main__':export()
