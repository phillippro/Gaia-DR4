"""Verify valid cadence counts, coverage of the two published times, and time conventions."""
from pathlib import Path
import numpy as np
import csv,sys
from collections import Counter
root=Path(__file__).resolve().parent
with (root/'manifest.csv').open() as f:
    meta=list(csv.DictReader(f))
with Path(sys.argv[1]).open(encoding='utf-8-sig') as f:
    duos={r['host'].split()[1]:r for r in csv.DictReader(f) if r['mission']=='Kepler' and r['kind']=='duo' and r['pool']!='veto'}
A=np.load(root/'windows.npz',allow_pickle=False)
assert set(A.files)==set(duos)
assert len(meta)==len(duos)*18==len({(r['kic'],r['quarter']) for r in meta})
summary=[]
for k in sorted(duos,key=int):
    q=[r for r in meta if r['kic']==k]
    n=len(A[k])
    x=A[k]
    assert sum(int(r['n_valid']) for r in q)==n
    assert n and 120<x[0]<x[-1]<1610 and np.min(np.diff(x))>0.02
    assert np.all(np.isfinite(x)) and x.dtype==np.float64
    signal=duos[k]
    count=Counter(r['status'] for r in q)
    rr=dict(kic=k,valid_cadences=n,n_ok=count['ok'],n_no_file=count['no_file'],n_unavailable=count['unavailable'])
    for i in [1,2]:
        t=float(signal[f't{i}_bjd'])-2454833
        width=float(signal['duration_h'])/48
        rr[f't{i}_bkjd']=round(t,8)
        rr[f't{i}_n_in_nominal_duration']=int((abs(x-t)<=width).sum())
        rr[f't{i}_nearest_min']=round(abs(x-t).min()*1440,1)
    summary.append(rr)
with (root/'coverage.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(summary[0]))
    w.writeheader()
    w.writerows(summary)
print('Files',Counter(r['status'] for r in meta))
print('Total cadences',sum(s['valid_cadences'] for s in summary))
print('Poorly sampled',[(s['kic'],i) for s in summary for i in [1,2] if s[f't{i}_n_in_nominal_duration']<2])
