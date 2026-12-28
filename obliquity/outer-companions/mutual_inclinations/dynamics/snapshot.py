"""Record the immutable inputs for this particular local run."""
from pathlib import Path
import hashlib,json
here=Path(__file__).resolve().parent
spec=json.loads((here/'sources.json').read_text())
names=['sources.json']+spec['prior_reductions']+spec['literature_inputs']+list(spec['nasa']['queries'])+list(spec['esa']['queries'])
names+=['../common.py','../ranks.py','../raw/transit.csv','../../inputs/ps.csv','../../epoch_study/raw/nea.csv',
        '../../epoch_study/census.py','../../epoch_study/reduce.py']
names+=['../../epoch_study/results/'+x for x in ('transits.csv.gz','gaia_hosts.csv','nonannual_injections.csv','selection.csv','sample.csv')]
names+=['../results/'+x for x in ('gaia_only_profiles.csv','astro_orbits.csv')]
names+=['../results/draws/'+x.name for x in (here/'../results/draws').glob('*_refined_?.npz')]
assert len(names)==len(set(names))
with open(here/'inputs.sha256','x') as f:
    for x in sorted(names):
        f.write(hashlib.sha256((here/x).read_bytes()).hexdigest()+'  '+x+'\n')
print(len(names),'input files')
