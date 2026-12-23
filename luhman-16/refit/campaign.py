"""Deterministic, resumable null calibration and blind two-component recoveries."""
import argparse
import concurrent.futures
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time
import traceback

import numpy as np
from fitter import DIR, LL, NIT, VAR, STATUS, TARGET, YEAR, scan, scale
from simulate import CHUNK, SEED, LAWS, noise, geometry, Injection

# The search never receives the period grid used to generate the injections.
PERIODS = (10., 20., 28.31, 40., 62.29, 80., 100., 125., 150., YEAR/2,
           TARGET, 250., 300., 335., YEAR, 400.)
PRIMARY = ('cluster', 'mixture')
KEEP, OVER = 8, 5
COLUMNS = ('peak', 'best_host', 'best_period', 'rank', 'fixed', 'fixed_b',
           'top4', 'expanded', 'slow', 'maxiter', 'p0', 'p1', 'plx0', 'plx1',
           'a0', 'b0', 'hst0', 'common0', 'a1', 'b1', 'hst1', 'common1',
           'iter0', 'iter1', 'iter_fixed', 'restart0', 'restart_signal', 'restart_fixed',
           'restart_min', 'restart_max', 'restart_count')
SOURCES = ('campaign.py', 'fitter.py', 'simulate.py', 'core.hpp', 'scan.hpp', 'engine.cpp')


def mass_grid(d, host, period, fine=False):
    # Spacing in angular amplitude keeps the crossings resolved at both ends.
    amps = [.08, .18, .26, .34, .42, .5, .58, .66, .74, .82, .9, .98, 1.06,
            1.14, 1.22, 1.32, 1.46, 1.65, 1.95, 2.35]
    if str(d['band']) == 'none':
        amps += [2.65, 3.05, 3.5, 4.1, 4.9]
    if fine:
        amps += [.13, .22, .30, .38, .46, .54, .62, .70, .78, .86, .94, 1.02, 1.10, 1.18, 1.27]
    fixed = [.054, .179275]
    if period in (100., TARGET, 300.):
        fixed += [.3, .5, 1.]
    k = scale(d['solution'], period)[host]
    return np.sort(fixed + [a/k for a in amps if min(abs(a/k-m) for m in fixed)*k > .007])


def label(law, host, period):
    return f'{law}_null' if host < 0 else f'{law}_{"AB"[host]}_{period:g}'


def plan(d, config):
    # Contiguous batches have matched seed indices for both hosts and all masses.
    specs = []
    for law in config['laws']:
        if config['null']:
            specs.append(dict(law=law, host=-1, period=0., masses=[0.],
                              count=config['null'], stage=0))
        if config['holdout']:
            specs.append(dict(law=law, host=-1, period=0., masses=[0.],
                              count=config['holdout'], stage=2))
        for period in config['periods']:
            for h in (0, 1):
                count = config['target'] if period == TARGET else config['regular']
                if not count:
                    continue
                masses = mass_grid(d, h, period, period == TARGET and config['fine'])
                specs.append(dict(law=law, host=h, period=period, masses=masses.tolist(),
                                  count=count, stage=1))
    for spec in specs:
        spec['label'] = label(spec['law'], spec['host'], spec['period'])
        if spec['stage'] == 2:
            spec['label'] += '_test'
        if spec['count'] % CHUNK:
            raise ValueError(f'Trial counts must be multiples of {CHUNK}')
    return specs


def summarise(r, keep=KEEP):
    # Compact transfer table. Unrounded fitted states and all candidate
    # statistics remain in full/ for verification.
    states, peaks = r['states'], r['peaks']
    ndraw = len(states)
    if not np.isfinite(states).all() or np.any(states[:, :, STATUS]):
        raise ValueError("Invalid or unconverged state")
    if not np.isfinite(peaks).all():
        raise ValueError("Incomplete peak list")
    z = peaks[:, :, :keep, 2]
    idx = z.reshape(ndraw, -1).argmax(axis=1)
    h, rank = np.divmod(idx, keep)
    win = peaks[np.arange(ndraw), h, rank]
    # For expanded validation, nuisance diagnostics describe the full
    # expanded winner. Its score is stored separately from the top-K scan.
    u, a = states[:, 0], states[:, 1]
    fixed = 2*(states[:, 2:, LL]-u[:, None, LL])
    expanded = 2*(a[:, LL]-u[:, LL])
    np.testing.assert_allclose(expanded, peaks[:, :, :, 2].max(axis=(1, 2)), atol=1e-8)
    if np.min(fixed) < -1e-7:
        raise ValueError('Non-nested target')
    restart = r['restarts']
    if not np.isfinite(restart).all():
        raise ValueError('Missing second-start fit')
    h1 = restart[:, 1:1+2*peaks.shape[2]]
    return np.column_stack([win[:, 2], h, win[:, 0], rank+1, fixed[:, 0],
                            fixed[:, -1] if fixed.shape[1]>1 else np.zeros(ndraw),
                            z[:, :, :4].max(axis=(1, 2)), expanded, r['slow'], r['maxiter'],
                            u[:, 0], a[:, 0], u[:, 8], a[:, 8], np.sqrt(u[:, VAR]),
                            np.sqrt(a[:, VAR]), u[:, NIT], a[:, NIT], states[:, 2, NIT],
                            restart[:, 0], h1.max(axis=1), restart[:, -1],
                            restart.min(axis=1), restart.max(axis=1), (restart > .01).sum(axis=1)])


def generate(d, spec, part, ecc):
    h, p = spec['host'], spec['period']
    y, signs = noise(d, spec['law'], spec['stage'], part)
    if h < 0:
        return y, [(0, TARGET), (1, TARGET)]
    inj = Injection(d, geometry(part), signs, h, p, ecc)
    return np.concatenate([inj.add(y, m) for m in spec['masses']]), [(h, p)]


@lru_cache(None)
def read_data(path):
    with np.load(path, allow_pickle=False) as z:
        return dict(z)


def atomic_save(file, **arrays):
    tmp = file.with_suffix(f'.{os.getpid()}.tmp')
    with tmp.open('wb') as f:
        np.savez_compressed(f, **arrays)
    tmp.replace(file)


def run_one(job):
    data, out, config, spec, lo, hi = job
    name = f"{spec['label']}_{lo:05d}_{hi:05d}.npz"
    path = out/'parts'/name
    if path.exists() and (out/'full'/name).exists():
        return 0, ''
    try:
        d = read_data(data)
        batches = [generate(d, spec, i, config['ecc']) for i in range(lo, hi)]
        y = np.concatenate([a for a, t in batches])
        # Calibration and hold-out runs also check twice as many candidates.
        keep = config['keep']*(2 if spec['host'] < 0 else 1)
        r = scan(d, y, batches[0][1], keep=keep, over=config['over'])
        record = summarise(r, config['keep'])
        shape = (hi-lo, len(spec['masses']), CHUNK, len(COLUMNS))
        record = record.reshape(shape).transpose(1, 0, 2, 3).reshape(shape[1], -1, shape[3])
        atomic_save(out/'full'/name, **r)
        atomic_save(path, record=record)
        return len(y), ''
    except Exception:
        return 0, name+'\n'+traceback.format_exc()


def file_digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def initialise(data, out, cfg):
    d = read_data(data)
    specs = plan(d, cfg)
    manifest = dict(config=cfg, specs=specs, columns=list(COLUMNS), seed=SEED, chunk=CHUNK,
                    sha256={f: file_digest(DIR/f) for f in SOURCES}, input_sha256=file_digest(data),
                    span_days=float(np.ptp(d['rows'][:, 2])*YEAR),
                    python=platform.python_version(), numpy=np.__version__,
                    compiler=os.environ.get('REFIT_COMPILER', 'see build log'))
    for sub in ('parts', 'full', 'records'):
        (out/sub).mkdir(parents=True, exist_ok=True)
    doc = out/'records'/'manifest.json'
    content = json.dumps(manifest, indent=2, sort_keys=True)+'\n'
    if doc.exists() and doc.read_text() != content:
        raise ValueError("Incompatible campaign directory. Use another output name.")
    doc.write_text(content)
    return specs


def batches(spec):
    n = spec['count']//CHUNK
    step = 5 if spec['host'] < 0 else 1
    for lo in range(0, n, step):
        yield lo, min(lo+step, n)


def combine(out, specs):
    for spec in specs:
        parts = []
        for lo, hi in batches(spec):
            with np.load(out/'parts'/f"{spec['label']}_{lo:05d}_{hi:05d}.npz") as z:
                parts.append(z['record'])
        table = np.concatenate(parts, axis=1)
        if table.shape != (len(spec['masses']), spec['count'], len(COLUMNS)):
            raise ValueError('Trial count mismatch')
        atomic_save(out/'records'/(spec['label']+'.npz'), record=table)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', type=Path, default=DIR/'work'/'joint.npz')
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--laws', choices=LAWS, nargs='+', default=list(PRIMARY))
    ap.add_argument('--periods', type=float, nargs='+', default=list(PERIODS))
    ap.add_argument('--null', type=int, default=20000)
    ap.add_argument('--holdout', type=int, default=5000)
    ap.add_argument('--regular', type=int, default=800)
    ap.add_argument('--target', type=int, default=2500)
    ap.add_argument('--coarse', action='store_true')
    ap.add_argument('--ecc', type=float, default=0.)
    ap.add_argument('--keep', type=int, default=KEEP)
    ap.add_argument('--over', type=int, default=OVER)
    args = ap.parse_args()
    cfg = {k: v for k, v in vars(args).items() if k not in ('data','out','workers','coarse')}
    cfg['fine'] = not args.coarse
    if (args.keep < 4 or args.over < 2 or args.workers < 1 or not 0 <= args.ecc < .9 or
            min(args.regular, args.target, args.holdout, args.null) < 0 or
            len(set(args.laws)) != len(args.laws) or len(set(args.periods)) != len(args.periods)
            or not all(10. <= p <= 400. for p in args.periods)):
        ap.error("Invalid or duplicate campaign entries")
    specs = initialise(args.data, args.out, cfg)
    jobs = [(args.data, args.out, cfg, spec, lo, hi)
            for spec in specs for lo, hi in batches(spec)]
    total = sum(len(s['masses'])*s['count'] for s in specs)
    print('Planned', len(jobs), 'batches,', total, 'data sets,', args.workers, 'workers', flush=True)
    start = time.perf_counter()
    errors = done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_one, j) for j in jobs]
        for i, fut in enumerate(concurrent.futures.as_completed(futures), 1):
            n, error = fut.result()
            done += n
            if error:
                errors += 1
                print(error, file=sys.stderr, flush=True)
            if i % 10 == 0 or i == len(jobs):
                print(f'{i}/{len(jobs)} batches, {done} new draws, {errors} errors, '
                      f'{time.perf_counter()-start:.1f} s', flush=True)
    if errors:
        raise RuntimeError('Incomplete fit batches. Inspect and rerun before analysis.')
    combine(args.out, specs)
    print('Combined and checked all records', flush=True)


if __name__ == '__main__':
    main()
