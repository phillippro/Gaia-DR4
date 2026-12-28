"""Early bright CLS sensitivity sample. Usage: python select_cls.py /path/to/rv_feasibility /path/to/stellar_parameters.csv
Source of stellar_parameters.csv:
https://github.com/leerosenthalj/CLSI/blob/689d49178f8cab5a0c8d5291035786423c530953/legacy_tables/stellar_parameters.csv
Li & Zhu 2026, AJ 172 24 section 4 (arXiv 2603.01534). Adapted cuts, not their published roster.
Wright main-sequence polynomial from 2005 erratum, arXiv astro-ph/0406338, page 7.
"""
from pathlib import Path
import csv,gzip,hashlib,sys
from collections import defaultdict
base=Path(sys.argv[1])
src=Path(sys.argv[2])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='0290ec96672ae8c798cb5e6979f255317bfaa58fe52bc4147b76a141c43515e7'
with src.open() as f:
    phot={r['name']:r for r in csv.DictReader(f)}
assert len(phot)==719
first=defaultdict(lambda:float('inf'))
with gzip.open(base/'inputs/velocities.tsv.gz','rt') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['tel'] in ['k','j']:
            first[r['name']]=min(first[r['name']],float(r['jd']))
c=[1.11255,5.79062,-16.76829,76.47777,-140.08488,127.38044,-49.71805,-8.24265,14.07945,-3.43155]
rows=[]
with open(base/'results/targets.tsv') as f:
    for t in csv.DictReader(f,delimiter='\t'):
        if t['match']!='pass' or int(t['kept_visits'])<13: continue
        name=t['name']
        x=phot[name]
        bv=float(x['bvcolor']) if x['bvcolor'] else float('nan')
        mv=float(x['mv']) if x['mv'] else float('nan')
        delta=mv-sum(a*bv**j for j,a in enumerate(c))
        phot_ok=bv<1.2 and abs(delta)<2.5
        early=first[name]<2453371.5
        bright=float(t['G'])<8
        omit=name in '12661 130322 143761 179949 74156 28185 33636'.split()
        subset=early and bright and not omit
        rows.append([name,t['hip'],t['dr4_source_id'],t['G'],first[name],bv,mv,round(delta,5),int(omit),int(subset),int(subset and phot_ok)])
assert len(rows)==490 and len({r[0] for r in rows})==490
assert sum(r[-2] for r in rows)==349 and sum(r[-1] for r in rows)==338
with open('early_bright.csv','w') as f:
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow('name hip dr4_source_id G first_keck_jd BV MV delta_MV omit_LZ early_bright early_bright_phot'.split())
    writer.writerows(rows)
