"""Frozen follow-up in the independently drawn magnitude 6–7 field."""
from select_new import *
from roster import candidate,cols
def main():
 a=candidate(*bins[0])
 b=read(Path('raw/catalog_06.csv'))
 start=int(b[-1]['random_index'])
 u=[x for x in a if int(x['random_index'])>start]
 print('candidates',len(u))
 q={}
 for k,v in enumerate([u[:64],u[64:]]):
  ids=','.join(x['source_id'] for x in v)
  q[f'checkframe{k}.csv']=tap('SELECT '+cols+' FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE g.source_id IN ('+ids+')')
  q[f'checksingle{k}.csv']=tap('SELECT source_id,parallax,parallax_error,astrometric_params,astrometric_n_good_obs_al,ruwe FROM gaiadr4.all_source_astrometry WHERE source_id IN ('+ids+')')
 Path('inputs/checkrequests.json').write_text(json.dumps(q,indent=2)+'\n')
 if '--select' not in sys.argv:return
 import gzip
 w=set(gzip.open("inputs/census.txt.gz","rt").read().split())
 assert len(w)==529726
 excluded=set(Path('inputs/previous_ids.txt').read_text().split())
 for tag in ['orbit','focus','bright','faint']:excluded.update(lookup(Path('inputs/'+tag+'.tsv')))
 d={x['source_id']:x for k in range(2) for x in read(Path('raw/checkframe%d.csv'%k))}
 rows=[]
 for i,v in enumerate(u):
  sid=v['source_id']
  if sid in excluded or sid in w or sid not in d or d[sid]['has_epoch_astrometry'].lower()!='true':continue
  rows.append(dict(d[sid],band=6,order=i+1))
 print('eligible',len(rows))
 assert len(rows)>=96
 req('check',rows[:96])
if __name__=='__main__':main()
