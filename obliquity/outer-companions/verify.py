"""Check frozen inputs, reproduce tables and verify distinct counts and units."""
from pathlib import Path
import csv, hashlib, json, subprocess, sys
root=Path(__file__).resolve().parent
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((root/'provenance.json').read_text())['inputs']
assert {'ps.csv','gec.csv','tepcat.csv','friends.html','dai_fig1.svg'} <= set(manifest)
for line in (root/'inputs.sha256').read_text().splitlines():
    value,name=line.split()
    assert digest(root/name)==value
out=root/'results'
before={p:digest(p) for p in out.glob('*') if p.suffix in ('.csv','.json')}
subprocess.run([sys.executable,str(root/'crossmatch.py')],check=True)
assert all(digest(p)==v for p,v in before.items())
def read(name):
    with (root/name).open(newline='') as stream:
        return list(csv.DictReader(stream))
sample=read('results/host_screen.csv')
short=read('results/shortlist.csv')
assert len(sample)==len(set(r['source_id'] for r in sample))==303
assert len(short)==len(set(r['host'] for r in short))==24
assert sum(bool(r['joint_outer']) for r in short)==12
assert sum(float(r['joint_mass_Mj'] or 0)>=13 for r in short)==3
sizes=json.loads((root/'selection.json').read_text())
assert sizes['inputs/gec.csv']['archive_rows']==9595
assert len(read('inputs/gec.csv'))==sizes['inputs/gec.csv']['included']==141
for name,meta in sizes.items():
    if name=='inputs/tepcat.csv':continue
    assert len(read(name))==meta['included'] <= meta['archive_rows'], name
ids={r['source_id']:r['host'] for r in sample}
ast={ids[r['source_id']] for r in read('inputs/gec.csv') if r['source_id'] in ids and '-ASOI-' in r['gaia_candidate_id']}
assert ast=={'HD 39091','TOI-677'}
rv={ids[r['source_id']] for f in ('single','multiple') for r in read('inputs/rv_constrained_'+f+'_systems.csv') if r['source_id'] in ids} - {'HD 80606'}
assert rv=={r['host'] for r in short if r['Gaia_RV_fit_periods_d']}
assert len(rv)==18 and len(rv|ast)==19
assert all(0<=float(r['i_deg'])<=180 for r in read('results/rv_entries.csv'))
print('PASS. Frozen inputs, table replay, ID counts, selected masses and inclination ranges checked.')
