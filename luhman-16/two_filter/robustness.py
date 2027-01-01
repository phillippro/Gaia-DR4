"""Report the largest Monte Carlo bounds, allowing for all listed comparisons."""
import argparse
import csv
from collections import defaultdict
from functools import lru_cache
import math
from pathlib import Path
from verify import DIR, VISITS, read, close


@lru_cache(None)
def upper(k,n,alpha):
    """Invert the binomial lower tail for the one-sided exact upper bound."""
    if k==n:
        return 1.
    c = math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
    lo,hi = k/n,1.
    for _ in range(50):
        p = (lo+hi)*.5
        term = math.exp(c+k*math.log(p)+(n-k)*math.log1p(-p))
        tail = term
        for j in range(k,0,-1):
            term *= j*(1-p)/((n-j+1)*p)
            tail += term
        if tail>alpha:
            lo = p
        else:
            hi = p
    return hi


def groups(folder):
    comparisons = defaultdict(list)
    for r in read(folder,'benchmark'):
        t = r['test']
        if t not in ('target','blind'):
            continue
        group = 'omissions' if r['variant'] in VISITS else (
            'eccentric' if float(r['ecc']) else 'circular')
        comparisons[group,t,r['host']].append(r)
    for file,test in [('stress','target'),('direct','likelihood_ratio')]:
        for r in read(folder,file):
            comparisons[file,test,r['host']].append(r)
    trials = sum(len(rs) for rs in comparisons.values())
    if trials!=304:
        raise ValueError('Incomplete family')
    for (group,test,h),rows in comparisons.items():
        family = []
        for r in rows:
            k,n = int(r.get('weak',r.get('as_large'))),int(r['n'])
            close(upper(k,n,.05),r['upper95'])
            family.append(dict(group=group,test=test,host=h,comparisons=len(rows),total=trials,
                               variant=r['variant'],law=r['law'],case=r.get('case',''),
                               tail_count=k,n=n,rate=k/n,upper95=float(r['upper95']),
                               simultaneous_upper95=round(upper(k,n,.05/trials),10)))
        yield max(family,key=lambda z:z['simultaneous_upper95'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=DIR/'results')
    args = parser.parse_args()
    rows = list(groups(args.results))
    with (args.results/'robustness.tsv').open('w',encoding='utf8',newline='') as f:
        writer = csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for h in 'AB':
        worst = max((r for r in rows if r['host']==h),key=lambda r:r['simultaneous_upper95'])
        print(h,worst['group'],worst['test'],worst['simultaneous_upper95'])


if __name__=='__main__':
    main()
