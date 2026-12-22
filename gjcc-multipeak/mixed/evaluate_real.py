"""Unblind only after a fixed astrometry-only list has been written to blind.csv.
A published SB1 period is evidence for one orbit and is not a guarantee of the photocentre orbit.
"""
from pathlib import Path
import csv,json,os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np
D=Path(__file__).resolve().parent
def rows(f):return list(csv.DictReader(open(f)))
def main():
    data=rows(D/'blind.csv');sb={r['source_id']:r for r in rows(D.parent/'newtest/selection.csv')}
    assert len({d['source_id'] for d in data})==len(data)
    P=np.array([float(sb[d['source_id']]['period']) for d in data])
    for i,r in enumerate(data):
        r['P_SB1']=P[i]
        for col in ['raw','clean','adopt']:
            r[col+'_frac']=abs(float(r[col])/P[i]-1)
    ans={'n':len(data),'planned':len(sb)}
    for s,m,q in [('ML4','accepted','adopt'),('delta','baseline_delta','raw'),('rescan','baseline_rescan','clean')]:
        x=np.array([float(d[q]) for d in data]);a=np.array([int(d[m])==1 for d in data])
        same=abs(x/P-1)<.05
        rng=np.random.default_rng(41005)
        r=np.array([np.sum((np.abs(x/rng.permutation(P)-1)<.05)&a) for j in range(1999)])
        ans[s]=dict(selected=int(a.sum()),match=int(same.sum()),both=int((a&same).sum()),shuffle_mean=float(r.mean()),shuffle_ge_observed=int((r>=(a&same).sum()).sum()))
    print(ans)
    with open(D/'unblinded.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader();w.writerows(data)
    (D/'unblind.json').write_text(json.dumps(ans,indent=2))
if __name__=='__main__':main()
