"""Summarize real stars separately from injected tests. No truth labels."""
import csv,gzip
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent
p=D/'observed.csv'
with (p.open() if p.exists() else gzip.open(str(p)+'.gz','rt')) as f:
    t=list(csv.DictReader(f))
assert len(t)==len({s['source_id'] for s in t})
cols='source_id region G n oo oo_period v5_deploy v5_period v6_deploy v6_period v6_p2 v6_p3 v6_origin margin reliability grade'.split()
out=D/'results';out.mkdir(exist_ok=True)
c=Counter()
with (out/'review_stars.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['queue']+cols)
    w.writeheader()
    for s in t:
        a,b,o=s['v5_deploy']=='True',s['v6_deploy']=='True',s['oo']=='1'
        grp='both_agree' if a and b and abs(float(s['v6_period'])/float(s['v5_period'])-1)<.05 else 'both_disagree' if a and b else 'v6_only' if b else 'v5_only' if a else 'oo_only' if o else 'neither'
        c[grp,s['grade'],int(o)]+=1
        if grp not in ('both_agree','neither'):
            w.writerow(dict(queue=grp,**{k:s[k] for k in cols}))
with (out/'field_summary.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['group','grade','oo','n'])
    for k,v in sorted(c.items()):w.writerow([*k,v])
print(len(t),sum(c.values()))
