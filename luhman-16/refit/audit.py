"""Exhaustive period profiles and fit-restart checks, independent of calibration."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from fitter import DIR, LL, VAR, NIT, YEAR, TARGET, fit, scan, dispersed
from campaign import KEEP, OVER, PRIMARY, PERIODS
from simulate import noise, geometry, Injection


def write_rows(file, rows):
    with file.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def exhaustive(d, y, name, out):
    # Include *every* parabolically interpolated screening maximum as well
    # as all 2 x 960 original frequencies. No injected frequency is supplied.
    z = scan(d, y, keep=500, over=OVER, screen=True)
    freq = z['frequency']
    s = z['states'][0, 0]
    peaks = z['peaks'][0]
    best = np.unravel_index(np.nanargmax(peaks[:, :KEEP, 2]), (2, KEEP))
    hp, rank = best
    pp, _, score, _ = peaks[hp, rank]
    g = np.zeros_like(z['screen'][0])
    for h in range(2):
        for j, f in enumerate(freq):
            p, _, _ = fit(d, s, y, h, 1./f, tol=2.e-7)
            q, _, _ = fit(d, dispersed(d), y, h, 1./f, tol=2.e-7)
            g[h, j] = 2*(max(p[LL], q[LL])-s[LL])
    if name == 'observed':
        table = [dict(period_d='%.10g' % (1/f), screen_A='%.9g' % z['screen'][0, 0, k],
                      screen_B='%.9g' % z['screen'][0, 1, k],
                      profile_A='%.9g' % g[0, k], profile_B='%.9g' % g[1, k])
                 for k, f in enumerate(freq)]
        write_rows(out/'observed_scan.tsv', table)
    h, k = np.unravel_index(np.argmax(g), g.shape)
    best_all = np.unravel_index(np.nanargmax(peaks[:, :, 2]), peaks.shape[:2])
    return dict(data=name, short_host="AB"[hp], short_period=round(pp, 7), short_gain=round(score, 7),
                all_peaks=int(np.isfinite(peaks[:, :, 2]).sum()), all_rank=int(best_all[1]+1),
                all_host="AB"[best_all[0]], all_period=round(peaks[best_all][0], 7),
                all_gain=round(peaks[best_all][2], 7), grid_host="AB"[h],
                grid_period=round(1/freq[k], 7), grid_gain=round(g[h, k], 7))


def restarts(d, y, host, period, law, amp):
    # For each realisation, compare against a third, perturbed start and
    # re-optimise the fixed-period and winning alternatives from this extra start.
    check = scan(d, y, [(host, period)], keep=KEEP, over=OVER)
    deltas = []
    for j, row in enumerate(y):
        h, rank = check['winner'][j]
        peak = check['peaks'][j, h, rank, 0]
        alt_start = d['start'].copy()
        alt_start[VAR] = [1.5, 1.5, .8, .3]
        alt_start[:4] += np.array([.10, .002, .02, .004])*(-1)**j
        s, _, _ = fit(d, alt_start, row, tol=1e-8)
        ll = [s[LL]]
        for k, f in [(h, peak), (host, period)]:
            x, _, _ = fit(d, alt_start, row, k, f, tol=1e-8)
            ll.append(x[LL])
        deltas.append(2*(np.array(ll)-check['states'][j, :, LL]))
    delta = np.asarray(deltas)
    for i, model in enumerate(('null', 'winner', 'fixed')):
        yield dict(law=law, host="AB"[host], period_d=period, amp_mas=amp,
                   model=model, n=len(delta), larger_0p01=int((delta[:, i]>.01).sum()),
                   larger_1=int((delta[:, i]>1.).sum()), worse_1=int((delta[:, i]<-1.).sum()),
                   max_gain=round(delta[:, i].max(), 7), min_gain=round(delta[:, i].min(), 7))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=DIR/'work'/'joint.npz')
    parser.add_argument('--out', type=Path, default=DIR/'results')
    parser.add_argument('--n', type=int, default=50)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    d = dict(np.load(args.data))
    rows = [exhaustive(d, d['y'], 'observed', args.out)]
    print(rows[-1], flush=True)
    summary = []
    for law in PRIMARY:
        for i, (period, amp) in enumerate([(100., 0.), (214.48, .58), (365.25, 1.), (300., 2.35)]):
            y, signs = noise(d, law, 3, i, args.n)
            geom = geometry(i, args.n, stage=3)
            for h in (0, 1):
                if not amp and h:
                    continue
                inj = Injection(d, geom, signs, h, period)
                z = inj.add(y, amp/inj.alpha)
                tag = f'{law}_{"AB"[h]}_{period:g}d_{amp:g}mas' if amp else law+'_null'
                rows.append(exhaustive(d, z[0], tag, args.out))
                print(rows[-1], flush=True)
                summary.extend(restarts(d, z, h, period, law, amp))
                write_rows(args.out/'search_check.tsv', rows)
                write_rows(args.out/'restart_check.tsv', summary)


if __name__ == '__main__':
    main()
