"""Match the all-source astrometric count, irrespective of adopted model."""
from queries import *
from select_new import read
s=read(Path('inputs/bright.tsv'))+read(Path('inputs/faint.tsv'))
jobs={}
for j in range(10):
 ids=[x['source_id'] for x in s[j*96:j*96+96]]
 q='SELECT source_id,parallax,parallax_error,astrometric_params,astrometric_n_good_obs_al,ruwe FROM gaiadr4.all_source_astrometry WHERE source_id IN ('+','.join(ids)+')'
 jobs['single_%d.csv'%j]=tap(q)
Path('inputs/single.json').write_text(json.dumps(jobs,indent=2)+'\n')
