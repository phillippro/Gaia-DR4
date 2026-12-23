"""Summarise complete simulations, including paired Monte Carlo intervals."""
import argparse
import concurrent.futures
import csv
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np
from campaign import (COLUMNS, DIR, PRIMARY, SOURCES, TARGET, LL, VAR, YEAR, batches, file_digest,
                      label, read_data, scan, scale, summarise)
from fitter import masses
from simulate import groups, SEED

BSEED = 161695
CONTROLS = ('clean', 'drift', 'f606', 'independent', 'visit', 'eccentric', 'observed')
NAMES = ('blind50', 'blind90', 'blind95', 'any95', 'data95', 'pc95', 'fixed95', 'known95')
Z = NormalDist().inv_cdf(.975)
MIN_POWER = NormalDist().cdf(-1.)


def tsv(path, rows):
    if not rows:
        return
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.10g') if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})


def wilson(k, n):
    p = k/n
    centre = (p+Z**2/(2*n))/(1+Z**2/n)
    radius = Z*np.sqrt(p*(1-p)/n+Z**2/(4*n*n))/(1+Z**2/n)
    return max(0., centre-radius), min(1., centre+radius)


def observed(d, periods, keep, over):
    tests = [(h, p) for p in sorted(set(periods) | {TARGET}) for h in range(2)]
    z = scan(d, d['y'], tests, keep=keep, over=over, screen=True)
    null, win = z['states'][0, :2]
    h, k = z['winner'][0]
    p = z['peaks'][0, h, k]
    base = 13 if str(d['band'])=='none' else 15 + 2*int(d['drift'])
    fixed = {(host, per): 2*(x[LL]-null[LL])
             for (host, per), x in zip(tests, z['states'][0, 2:])}
    n = d['rows'][:, 0].astype(int)
    gaia = n != 2
    solution = dict(y_rows=len(n), g_visits=int(gaia.sum()), hst_visits=int((~gaia).sum()//2),
                    gaia_sequences=len(np.unique(groups(d, True)[gaia])),
                    hst_filter=str(d['band']), frame_drift=bool(d['drift']),
                    independent=bool(d['independent']), clean=bool(d['clean']),
                    span_days=float(np.ptp(d['rows'][:, 2])*YEAR),
                    n_frequencies=len(z['frequency']), binary=null[:base].tolist(),
                    mass_mj=masses(null).tolist(), jitter=np.sqrt(null[VAR]).tolist(),
                    loglike=float(null[LL]), peak_host='AB'[h], peak_period=float(p[0]),
                    peak_score=float(p[2]), peak_jitter=np.sqrt(win[VAR]).tolist(),
                    peak_orbit=win[:base].tolist(), peak_wave=win[base:base+4].tolist(),
                    fixed_score=[float(fixed[j,TARGET]) for j in range(2)],
                    fixed_fit=[z['states'][0, 2+tests.index((j,TARGET)), :26].tolist()
                               for j in range(2)],
                    per_mj_mas=scale(null, TARGET).tolist(),
                    counts=np.bincount(n).tolist(),
                    outliers=[int((d['diag'][n==i, 3]<.5).sum()) for i in range(3)],
                    max_leverage=float(d['leverage'].max()))
    return solution, fixed


def as_columns(record):
    return {name: record[..., i] for i, name in enumerate(COLUMNS)}


def threshold(samples, reps, stream, probability=.99):
    """The bootstrap k-th order statistic is mapped from Beta(k,n+1-k)."""
    vals = np.sort(samples)
    n = len(vals)
    k = int(np.ceil(probability*(n-1)))+1
    rng = np.random.default_rng([BSEED, stream])
    ranks = np.minimum(n-1, (n*rng.beta(k, n+1-k, size=reps)).astype(int))
    return vals[k-1], vals[ranks]


def load_record(path, spec):
    with np.load(path/(spec['label']+'.npz')) as z:
        record = z['record']
    if record.shape != (len(spec['masses']), spec['count'], len(COLUMNS)):
        raise ValueError('Wrong record dimensions')
    if not np.isfinite(record).all():
        raise ValueError('Incomplete record')
    return record


def get_null(path, law, test=False):
    name = label(law, -1, 0.)+('_test' if test else '')
    with np.load(path/(name+'.npz')) as z:
        return as_columns(z['record'][0])


def calibration(path, variant, law, obs, reps):
    null = get_null(path, law)
    check = get_null(path, law, True)
    n, ntest = len(null['peak']), len(check['peak'])
    peak = null['peak']
    fixed = np.maximum(null['fixed'], null['fixed_b'])
    q, qs = threshold(peak, reps, 1)
    known, ks = threshold(fixed, reps, 2)
    # At least Phi(-1) probability of rejecting the tested mass under
    # zero signal. This protects against unusually low observed maxima.
    floor, floors = threshold(peak, reps, 4, MIN_POWER)
    nhit = int(np.sum(check['peak']>q))
    low, high = wilson(nhit, ntest)
    nhit_known = int(np.sum(np.maximum(check['fixed'], check['fixed_b'])>known))

    def tail(x, val):
        return (1+int(np.sum(x>=val)))/(1+len(x))

    row = dict(variant=variant, law=law, nulls=n, threshold=q,
               threshold_lo=np.quantile(qs, .025), threshold_hi=np.quantile(qs, .975),
               observed=obs['peak_score'], global_tail=tail(peak, obs['peak_score']),
               global_tail_hits=int(np.sum(peak>=obs['peak_score'])),
               power_floor=floor, power_constrained=max(obs['peak_score'], floor),
               observed_214_A=obs['fixed_score'][0], observed_214_B=obs['fixed_score'][1],
               target_threshold=known, target_tail=tail(fixed, max(obs['fixed_score'])),
               holdout=ntest, false_alarms=nhit, false_fraction=nhit/ntest,
               false_lo=low, false_hi=high, target_false_alarms=nhit_known,
               target_false_fraction=nhit_known/ntest,
               top4_threshold=np.quantile(null['top4'], .99, method='higher'),
               top16_threshold=np.quantile(null['expanded'], .99, method='higher'),
               gained_by_16=int(np.sum(null['expanded']>peak+1e-6)),
               changed_at_threshold=int(np.sum((null['expanded']>q) & (peak<=q))),
               frac_extra_start_null=float(np.mean(null['restart0']>.01)))
    return row, (q, qs, known, ks, floor, floors)


def crossing(mass, power, level):
    """Last upward crossing. All larger tested masses must pass.

    If no bracket exists return signed infinity, never extrapolate.
    power can be a single curve or an array of paired bootstrap curves.
    """
    m = np.asarray(mass)
    y = np.atleast_2d(power)
    last = np.max(np.where(y < level, np.arange(len(m)), -1), axis=1)
    j = np.clip(last, 0, len(m)-2)
    i = np.arange(len(j))
    rise = y[i,j+1]-y[i,j]
    out = m[j]+(m[j+1]-m[j])*(level-y[i,j])/np.where(rise>0, rise, 1.)
    out[last == -1] = -np.inf
    out[last == len(m)-1] = np.inf
    return out


def quantiles(crossings):
    """Retain censoring in the interval. Do not discard failed brackets."""
    low, high = np.quantile(crossings, [.025, .975], method='nearest')
    return (low if np.isfinite(low) else None, high if np.isfinite(high) else None)


def estimate(mass, z, correct, observed, fixed, thresholds, targeted):
    """Resample whole trial indices across the grid and recalibrate the cutoff.

    The same trial noise and orbit are reused at all masses. Sampling cells
    independently would scramble their statistical dependence.
    """
    q, qb, kq, kb, floor, floors = thresholds
    n = z['peak'].shape[1]
    reps = len(qb)
    rng = np.random.default_rng([BSEED, 3])
    boot = np.empty((reps+1, 8 if targeted else 6))
    constrained = np.maximum(observed, np.r_[floor, floors])
    for lo in range(0, reps+1, 32):
        hi = min(lo+32, reps+1)
        if not lo:
            # Include the actual estimate at index zero.
            idx = np.vstack((np.arange(n), rng.integers(n, size=(hi-1, n))))
            cut = np.r_[q, qb[:hi-1]]
            known = np.r_[kq, kb[:hi-1]]
        else:
            idx = rng.integers(n, size=(hi-lo, n))
            cut = qb[lo-1:hi-1]
            known = kb[lo-1:hi-1]
        peak = z['peak'].T[idx]
        detect = peak > cut[:, None, None]
        strict = (detect & correct.T[idx]).mean(axis=1)
        for i, level in enumerate((.50, .90, .95)):
            boot[lo:hi, i] = crossing(mass, strict, level)
        boot[lo:hi, 3] = crossing(mass, detect.mean(axis=1), .95)
        boot[lo:hi, 4] = crossing(mass, (peak>observed).mean(axis=1), .95)
        boot[lo:hi, 5] = crossing(mass, (peak>constrained[lo:hi, None, None]).mean(axis=1), .95)
        if targeted:
            direct = z['fixed'].T[idx]
            boot[lo:hi, 6] = crossing(mass, (direct>fixed).mean(axis=1), .95)
            boot[lo:hi, 7] = crossing(mass, (direct>known[:, None, None]).mean(axis=1), .95)
    out = {}
    for j, name in enumerate(NAMES):
        value = lo95 = hi95 = None
        status = ''
        if j < boot.shape[1]:
            v = boot[0,j]
            if np.isfinite(v):
                value = v
                lo95, hi95 = quantiles(boot[1:,j])
                status = 'bracketed'
            else:
                status = 'below' if v < 0 else 'above'
        out[name] = value
        out[name+'_lo'], out[name+'_hi'], out[name+'_status'] = lo95, hi95, status
    return out


def fit_stats(z, header):
    stats = dict(header)
    stats.update(n=len(z['peak']), max_iterations=int(z['maxiter'].max()),
                 long_starts=int(z['slow'].sum()), restart_wins=int(z['restart_count'].sum()),
                 null_wins=int((z['restart0']>.01).sum()),
                 signal_wins=int((z['restart_signal']>.01).sum()),
                 max_null_gain=float(z['restart0'].max()),
                 orbit_changed=int((np.abs(z['p0']-z['p1'])>1e-6).sum()),
                 noise_changed=int((np.max([np.abs(z[x+'0']-z[x+'1'])
                                            for x in ('a','b','hst','common')], axis=0)>1e-6).sum()))
    for name in ('p0','p1','plx0','plx1','a0','a1','b0','b1','hst0','hst1','common0','common1'):
        q = np.quantile(z[name], [.16,.5,.84])
        stats[name+'_16'], stats[name+'_50'], stats[name+'_84'] = q
    return stats


def one_curve(task):
    path, spec, variant, law, obs, fixed, thresholds = task
    z = as_columns(load_record(path, spec))
    n = spec['count']
    host, period = spec['host'], spec['period']
    alpha = obs['per_mj_mas'][host]*(period/TARGET)**(2/3)
    mass = np.array(spec['masses'])
    correct_host = z['best_host']==host
    match = np.abs(1./z['best_period']-1./period) < .5/obs['span_days']
    q, qb, kq, kb, floor, floors = thresholds
    detect = z['peak']>q
    success = detect & correct_host & match
    alias = detect & correct_host & ~match
    wrong = detect & ~correct_host
    if not np.array_equal(success | alias | wrong, detect):
        raise ValueError('Incomplete classifications')
    base = dict(variant=variant, law=law, host='AB'[host], period_d=period)
    rows, diagnostics = [], []
    for j, m in enumerate(mass):
        k = int(success[j].sum())
        low, high = wilson(k, n)
        info = dict(base, mass_mj=m, alpha_mas=m*alpha)
        rows.append(dict(info, trials=n, detected=int(detect[j].sum()),
                         recovered=k, recovery=k/n, low95=low, high95=high,
                         wrong_host=int(wrong[j].sum()), alias=int(alias[j].sum()),
                         above_observed=int((z['peak'][j]>obs['peak_score']).sum()),
                         above_constrained=int((z['peak'][j]>max(obs['peak_score'],floor)).sum()),
                         above_fixed=int((z['fixed'][j]>fixed).sum()),
                         above_known=int((z['fixed'][j]>kq).sum()) if period==TARGET else None))
        if period==TARGET and m in (.054, .179275, .3, .5, 1.):
            diagnostics.append(fit_stats({name: v[j] for name, v in z.items()}, info))
    summary = dict(base, trials=n, per_mj_mas=alpha, grid_min=mass[0], grid_max=mass[-1],
                   observed_fixed=fixed, threshold=q)
    summary.update(estimate(mass, z, correct_host & match, obs['peak_score'],
                            fixed, thresholds, period==TARGET))
    return summary, rows, diagnostics


def check_records(work, manifest, audit=True):
    """Recount trials and, when requested, reconcile with the unrounded fits."""
    count = starts = iterations = long_runs = null_restart = alt_restart = fixed_restart = 0
    diff = 0.
    changed = 0
    null_fits = {}
    for spec in manifest['specs']:
        table = load_record(work/'records', spec)
        z = as_columns(table)
        n = z['peak'].size
        count += n
        keep = manifest['config']['keep']
        # Two starts for the null, all selected maxima and all fixed tests.
        starts += n*2*((3+4*keep) if spec['host'] < 0 else (2+2*keep))
        iterations = max(iterations, int(z['maxiter'].max()))
        long_runs += int(z['slow'].sum())
        null_restart += int((z['restart0']>.01).sum())
        alt_restart += int((z['restart_signal']>.01).sum())
        fixed_restart += int((z['restart_fixed']>.01).sum())
        diff = max(diff, float(z['restart0'].max()))
        changed += int((z['peak']-z['top4']>1e-6).sum())
        if not audit:
            continue
        for a, b in batches(spec):
            f = work/'full'/f"{spec['label']}_{a:05d}_{b:05d}.npz"
            with np.load(f) as pack:
                all_fits = dict(pack)
            if spec['stage'] == 0:
                null_fits.setdefault(spec['law'], []).append(all_fits['states'][:, 0].copy())
            reduced = summarise(all_fits, keep)
            chunk = manifest['chunk']
            check = reduced.reshape(b-a, len(spec['masses']), chunk, len(COLUMNS))
            check = check.transpose(1, 0, 2, 3).reshape(len(spec['masses']), -1, len(COLUMNS))
            np.testing.assert_allclose(table[:, a*chunk:b*chunk], check, atol=1e-12, rtol=1e-12)
    null_ranges = {}
    for law, samples in null_fits.items():
        params = np.concatenate(samples)
        major = np.linalg.svd(params[:, 9:13].reshape(-1,2,2), compute_uv=False)[:,0]
        total = (major / params[:, 8])**3 / params[:, 0]**2 * 1047.35
        mass_a = total/(1+params[:, 3])
        mass_b = total-mass_a
        scale_a, scale_b = (params[:,8]*((TARGET/YEAR)**2*m/1047.35)**(1/3)/m
                            for m in (mass_a,mass_b))
        values = dict(P_yr=params[:,0], ecc=params[:,1], q=params[:,3], plx=params[:,8],
                      mass_A_mj=mass_a, mass_B_mj=mass_b, per_mj_A=scale_a, per_mj_B=scale_b)
        null_ranges[law] = {k: np.quantile(v, [.025, .50, .975]).tolist()
                            for k, v in values.items()}
    return dict(data_sets=count, optimiser_starts=starts, max_iterations=iterations,
                null_refits_025_50_975=null_ranges,
                longer_than_200=long_runs, null_restart_better=null_restart,
                at_least_one_peak_restart_better=alt_restart,
                last_fixed_restart_better=fixed_restart, max_null_improvement=diff,
                best_outside_top4=changed, raw_records_checked=audit)


def execute(args):
    variants = ['primary'] + list(CONTROLS) if args.all else args.variants
    tasks, obs_all, calib, checks, setups, null_stats = [], {}, [], {}, {}, []
    sources = {f: file_digest(DIR/f) for f in SOURCES}
    for variant in variants:
        work = args.work/variant
        path = work/'records'
        manifest = json.loads((path/'manifest.json').read_text())
        if (sources != manifest['sha256'] or manifest['seed'] != SEED
                or manifest['columns'] != list(COLUMNS)):
            raise ValueError(f"Code or metadata mismatch for {variant}")
        cfg = manifest['config']
        data = variant if variant in ('clean','independent','drift','f606','gaia') else 'joint'
        file = args.work/(data+'.npz')
        if file_digest(file) != manifest['input_sha256']:
            raise ValueError("Input mismatch")
        d = read_data(file)
        obs, fixed = observed(d, cfg['periods'], cfg['keep'], cfg['over'])
        obs_all[variant] = obs
        setups[variant] = dict(input_sha256=manifest['input_sha256'],
                               config=cfg, python=manifest['python'], numpy=manifest['numpy'],
                               compiler=manifest['compiler'], chunk=manifest['chunk'])
        checks[variant] = check_records(work, manifest, args.audit)
        if variant in ('eccentric','observed'):
            reference = args.work/'primary'/'records'
            ref = json.loads((reference/'manifest.json').read_text())
            if (ref['input_sha256'] != manifest['input_sha256']
                    or ref['sha256'] != manifest['sha256']
                    or any(ref['config'][k]!=cfg[k] for k in ['over', 'keep'])):
                raise ValueError('Incompatible reference calibration')
        else:
            reference = path
        for law in (PRIMARY if variant=='observed' else cfg['laws']):
            row, thresholds = calibration(reference, variant, law, obs, args.bootstrap)
            if reference == path:
                calib.append(row)
                null_stats.append(fit_stats(get_null(path, law),
                                  dict(variant=variant, law=law, host='-', period_d=0.,
                                       mass_mj=0., alpha_mas=0.)))
            for spec in manifest['specs']:
                if spec['host'] < 0 or (spec['law'] != law and variant!='observed'):
                    continue
                val = fixed[spec['host'], spec['period']]
                tasks.append((path, spec, variant, law, obs, val, thresholds))
        print('Checked', variant, checks[variant], flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    rates, limits, diagnostics = [], [], list(null_stats)
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, (summary, rows, stats) in enumerate(pool.map(one_curve, tasks), 1):
            limits.append(summary)
            rates.extend(rows)
            diagnostics.extend(stats)
            if i % 10 == 0:
                print('Summarised', i, 'of', len(tasks), 'curves', flush=True)
    for name, rows in [('calibration',calib), ('limits',limits), ('recovery',rates),
                       ('nuisance',diagnostics)]:
        for controls in (False, True):
            study = 'gaia' if variants==['gaia'] else 'primary'
            sub = [r for r in rows if (r['variant']!=study)==controls]
            tsv(args.out/(('control_' if controls else '')+name+'.tsv'), sub)
    document = dict(observed=obs_all, verification=checks, setup=setups, seed=SEED,
                    bootstrap_seed=BSEED, replicates=args.bootstrap, minimum_power=MIN_POWER,
                    code_sha256=dict(sources, **{'reduce.py':file_digest(__file__)}))
    (args.out/'summary.json').write_text(json.dumps(document, indent=2, allow_nan=False)+'\n')
    print('Wrote', len(limits), 'curves and', len(rates), 'cells', flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--all', action='store_true')
    ap.add_argument('--variants', nargs='+', default=['primary'])
    ap.add_argument('--work', type=Path, default=DIR/'work')
    ap.add_argument('--out', type=Path, default=DIR/'results')
    ap.add_argument('--bootstrap', type=int, default=2000)
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--audit', action='store_true')
    execute(ap.parse_args())


if __name__ == '__main__':
    main()
