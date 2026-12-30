"""Summarize the archived survey table without refitting anything."""
from pathlib import Path
import csv,hashlib
root=Path(__file__).resolve().parent
src=root.parents[1]/'K2A0_1102.csv'
data=src.read_bytes()
blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
assert blob=='f2583966b0f8a908f50a4002f326b3d1e1775bde'
with src.open() as f:
    rows=list(csv.DictReader(f))
def write(name, table):
    with (root/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(table)
target='1310908754150989824'
assert len(rows)==len(set(i['source_id'] for i in rows))==1102
assert sum(int(i['n']) for i in rows)==99339
for r in rows:
    assert (r['status']=='ok')==(r['converged']==r['conv3']=='True')
    assert (r['in_band']=='True')==(10<=float(r['jointP'])<=1500)
    assert float(r['p_max'])==max(float(r['fap']),float(r['white_fap']))
retry=[r for r in rows if r['status']!='ok']
outside=[r for r in rows if r['status']=='ok' and r['in_band']=='False']
valid=[r for r in rows if r['status']=='ok' and r['in_band']=='True']
valid.sort(key=lambda r:-float(r['deltaBIC']))
assert (len(retry),len(outside),len(valid))==(55,1,1046)
assert min(float(r['p_family_proxy']) for r in valid)==1
other=[r for r in valid if r['source_id']!=target]
short=[r for r in other if float(r['deltaBIC'])>20]
assert len(short)==33 and sum(i['strict_sample']=='True' for i in short)==15
assert sum(float(r['deltaBIC'])>10 for r in other)==75
write('other_33.csv',short)
write('refit_55.csv',retry)
write('out_of_band.csv',outside)
lines=['# K2A0 survey coverage and other candidate signals','',
'The earlier [survey table](https://github.com/phillippro/Gaia-DR4/blob/main/k2a0-k3/K2A0_1102.csv) contains 1,102 unique Gaia DR4 sources and 99,339 visits. This audit recounts the stored results. It performs no new orbit fits. The later detailed study of Gaia DR4 '+target+' used 60 additional stars as calibration references.','',
'Both local fits converged on 1,047 sources. One refined period falls outside 10–1,500 days. Of the 1,046 usable results, 76 have ΔBIC > 10 and 34 have ΔBIC > 20. The detailed target ranks 22nd by ΔBIC among all usable results and ninth in the strict subset. Excluding it leaves 75 and 33 above those thresholds, respectively.','',
'## Other systems above ΔBIC 20','',
'The [search](https://github.com/phillippro/Gaia-DR4/blob/main/k2a0-k3/search.py) fits an extra circular astrometric orbit to two-orbit systems. Higher ΔBIC favours that added component under the adopted model. The larger of the two per-source false-alarm rates is shown. Every [survey-wide proxy](https://github.com/phillippro/Gaia-DR4/blob/main/k2a0-k3/tables.py) equals 1 after correction and truncation. Most simulations have insufficient resolution for a 1,102-target search. No row establishes a new companion.','',
'Gaia DR4 5001623663985701120 has a 101.153-day peak close to its existing 99.612-day orbit. Check the two frequencies jointly before treating the peak as distinct.']
for label,flag in [('Strict sample','True'),('Outside strict sample','False'),('Missing validation record','')]:
    grp=[r for r in short if r['strict_sample']==flag]
    lines+=['',f'### {label} ({len(grp)})','','| Gaia DR4 source ID | Known periods (d) | Extra period (d) | ΔBIC | Larger FAP | Trials per noise model |','|---|---:|---:|---:|---:|---:|']
    for r in grp:
        lines.append(f"| {r['source_id']} | {float(r['P1']):.3f} / {float(r['P2']):.3f} | {float(r['jointP']):.3f} | {float(r['deltaBIC']):.1f} | {float(r['p_max']):.3%} | {r['B']} |")
lines+=['','## Files','','[Original table](../../K2A0_1102.csv) · [Other 33 signals](other_33.csv) · [55 requiring refits](refit_55.csv) · [One out-of-band solution](out_of_band.csv) · [Audit script](audit.py)','','Import source_id as text to preserve all digits. The original table matches Git blob '+blob+'.']
(root/'Survey.md').write_text('\n'.join(lines)+'\n')
print(len(short),len(retry),len(outside),[i['source_id'] for i in valid].index(target)+1,[i['source_id'] for i in valid if i['strict_sample']=='True'].index(target)+1)
