"""Check selected observed peaks under band, sample and time changes."""
import argparse
from pathlib import Path
import numpy as np
from fitter import DIR, LL, TARGET, scan
from audit import write_rows


def omit(d, year):
    rows = d['rows']
    keep = np.floor(rows[:, 2]+2017.5)!=year
    peer = rows[:, 1].astype(int)
    if not np.array_equal(keep, keep[peer]):
        raise ValueError("Year cut splits a block")
    selected = rows[keep].copy()
    selected[:, 1] = (np.cumsum(keep)-1)[peer[keep]]
    # The stored full-sample parameters are only starting values here.
    # The search recomputes the model and precision on the subset.
    return dict(rows=selected, y=d['y'][keep], solution=d['solution'], start=d['start'],
                independent=d['independent'], drift=d['drift'])


def maximum(d):
    z = scan(d, d['y'])
    h, k = z['winner'][0]
    return int(h), float(z['peaks'][0, h, k, 0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, default=DIR/'work')
    parser.add_argument('--out', type=Path, default=DIR/'results'/'crosscheck.tsv')
    args = parser.parse_args()
    samples = {f: dict(np.load(args.work/(f+'.npz')))
               for f in ('joint','gaia','f606','drift','clean','independent')}
    tests = [maximum(samples[k]) for k in ('joint','gaia','f606')]+[(0,TARGET),(1,TARGET)]
    years = np.unique(np.floor(samples['joint']['rows'][:,2]+2017.5).astype(int))
    for year in years:
        samples['omit_'+str(year)] = omit(samples['joint'], year)
    rows = []
    for tag, d in samples.items():
        x = scan(d, d['y'], tests)
        null = x['states'][0,0]
        h, k = x['winner'][0]
        broad = x['peaks'][0,h,k]
        for (host, period), st in zip(tests, x['states'][0,2:]):
            rows.append(dict(sample=tag, n=len(d['y']), peak_host='AB'[h],
                             peak_d=round(broad[0],7), peak_gain=round(broad[2],7),
                             binary_yr=round(null[0],7), q=round(null[3],8),
                             plx_mas=round(null[8],7), common_mas=round(np.sqrt(null[24]),7),
                             host='AB'[host], test_d=round(period,7),
                             gain=round(2*(st[LL]-null[LL]),7)))
    write_rows(args.out, rows)


if __name__=='__main__':
    main()
