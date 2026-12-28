"""Collect only the tables used by this Letter from the two original releases."""
from pathlib import Path
from hashlib import sha256
import re
import csv

HERE=Path(__file__).resolve().parent
V2=HERE.parent/'iin'
V3=HERE.parent/'earlier_followup'

def collect():
    paths=[V2/'inputs/phot.csv']
    for project, names in [
        (V2, 'shape bounds phases rp_profiles rp_windows rp_spectra rp_sensitivity dilution'),
        (V3, 'optical_comparison optical_days rvs_test clock clock_chronology test_family forced_visits '
             'distance distance_limits radius_power radius_ceiling radius_profile w2_mixture '
             'radius_shared distance_echo group_robustness')
    ]:
        paths.extend(project/'results'/(name+'.csv') for name in names.split())
    assert paths[0].read_bytes()==(V3/'inputs/phot.csv').read_bytes()
    assert (V2/'aastex702.cls').read_bytes()==(V3/'aastex702.cls').read_bytes()
    inventory=[]
    for src in paths:
        buf=src.read_bytes()
        (HERE/'data'/src.name).write_bytes(buf)
        inventory.append([src.name,str(src.relative_to(HERE.parent)),sha256(buf).hexdigest()])
    with (HERE/'inventory.csv').open('w', newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['file','origin_in_paper','sha256'])
        wr.writerows(inventory)
    refs={}
    for p in (V2/'references.tex', V3/'revisions/iin_refs.tex'):
        for part in p.read_text().split(r'\bibitem')[1:]:
            rec=part.split(r'\end{thebibliography}')[0].strip()
            key=re.search(r'\{(\w+)\}',rec).group(1)
            assert key not in refs or refs[key]==rec
            refs[key]=rec
    order='blomme chugai deangeli mission dr4 laor mainzer montegriffo moran moriya snow recio gaiaxpy sa smith tartaglia tt tully'.split()
    bib=[r'\begin{thebibliography}{99}']+[r'\bibitem'+refs[k] for k in order]+[r'\end{thebibliography}']
    (HERE/'references.tex').write_text('\n'.join(bib)+'\n')
    print(f'{len(paths)} tables, {len(order)} references collected.')

if __name__=='__main__':
    collect()
