"""Alternative pairings are a descriptive sanity check, not independent trials."""
import csv,math,sys
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent
with (D/'real96.csv').open() as f: rows=list(csv.DictReader(f))
assert len(rows)==len(set(r['source_id'] for r in rows))==96
writer=csv.writer(sys.stdout)
writer.writerow('tolerance n_all n_fit n_match n_accepted_match wrong_matches wrong_pairs expected_if_shuffled'.split())
def good(p,q,tol):
    return abs(p/q-1)<tol
for tol in (.01,.02,.05,.1):
    m=Counter();wrong=nfit=accepted=0
    for r in rows:
        p=float(r['period_days'] or 'nan')
        if not math.isfinite(p): continue
        nfit+=1
        if good(p,float(r['P_SB1_days']),tol):
            m[r['reason']]+=1;accepted+=int(r['in_catalog'])
        wrong+=sum(good(p,float(d['P_SB1_days']),tol) for d in rows if d['source_id']!=r['source_id'])
    writer.writerow([tol,len(rows),nfit,sum(m.values()),accepted,wrong,nfit*(len(rows)-1),wrong/(len(rows)-1)])
    print(tol,m,file=sys.stderr)
