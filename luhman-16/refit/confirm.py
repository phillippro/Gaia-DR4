"""Independent simulations at the interpolated 214.48-day crossings."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np

from campaign import (CHUNK, DIR, PRIMARY, TARGET, COLUMNS, SOURCES, SEED, file_digest,
                      read_data, atomic_save, summarise, scan)
from reduce import as_columns, tsv, wilson
from simulate import geometry, noise, Injection

# Geometry and noise streams disjoint from calibration, training and audits.
STAGE = 7
CHECKS = ('pc95', 'blind95', 'known95', 'fixed95', 'benchmark')


def read_rows(file):
    with file.open(encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def run_batch(args):
    path, dst, cfg, spec, start = args
    d = read_data(path)
    h, law = spec['host'], spec['law']
    file = dst/f'{law}_{"AB"[h]}_{start:04d}.npz'
    if not file.exists():
        trials = []
        for part in range(start, start+2):
            base, signs = noise(d, law, STAGE, part)
            inj = Injection(d, geometry(part, stage=STAGE), signs, h, TARGET)
            trials.extend(inj.add(base, m) for m in spec['masses'])
        r = scan(d, np.concatenate(trials), [(h, TARGET)], keep=cfg['keep'], over=cfg['over'])
        atomic_save(file, **r)
    else:
        with np.load(file) as z:
            r = dict(z)
    z = summarise(r, cfg['keep'])
    return z.reshape(2, len(CHECKS), CHUNK, len(COLUMNS)).transpose(1,0,2,3).reshape(len(CHECKS), -1, len(COLUMNS))


def table(spec, record):
    z = as_columns(record)
    n = z['peak'].shape[1]
    good = ((z['best_host']==spec['host']) &
            (np.abs(1./z['best_period']-1./TARGET)<.5/spec['span']))
    strict = good & (z['peak'] > spec['blind'])
    above = z['peak']>spec['constrained']
    known = z['fixed']>spec['known']
    fixed = z['fixed']>spec['fixed']
    for j, kind in enumerate(CHECKS):
        metric = dict(pc95=above, blind95=strict, known95=known, fixed95=fixed, benchmark=strict)[kind]
        k = int(metric[j].sum())
        lo, hi = wilson(k, n)
        yield dict(law=spec['law'], host='AB'[spec['host']], check=kind,
                   period_d=TARGET, mass_mj=spec['masses'][j], trials=n, hits=k,
                   fraction=k/n, low95=lo, high95=hi, blind_hits=int(strict[j].sum()),
                   above_constrained=int(above[j].sum()), known_hits=int(known[j].sum()),
                   above_fixed=int(fixed[j].sum()), maxiter=int(z['maxiter'][j].max()),
                   slow=int(z['slow'][j].sum()))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', type=Path, default=DIR/'work'/'joint.npz')
    ap.add_argument('--results', type=Path, default=DIR/'results')
    ap.add_argument('--out', type=Path, default=DIR/'work'/'confirm')
    ap.add_argument('--n', type=int, default=4000)
    ap.add_argument('--workers', type=int, default=1)
    args = ap.parse_args()
    if args.n<=0 or args.n%(2*CHUNK):
        raise ValueError('Need a positive multiple of 100 trials')
    doc = json.loads((args.results/'summary.json').read_text())
    setup = doc['setup']['primary']
    cfg = setup['config']
    if any(doc['code_sha256'][f]!=file_digest(DIR/f) for f in SOURCES):
        raise ValueError('Refit implementation differs from the primary experiment')
    if setup['input_sha256']!=file_digest(args.data):
        raise ValueError('Input differs from the primary experiment')
    limits = read_rows(args.results/'limits.tsv')
    nulls = read_rows(args.results/'calibration.tsv')
    obs = doc['observed']['primary']
    specs = []
    for law in PRIMARY:
        q, = [r for r in nulls if r['law']==law]
        for h in (0, 1):
            row, = [r for r in limits if r['law']==law and r['host']=='AB'[h]
                    and float(r['period_d'])==TARGET]
            masses = [float(row[name]) for name in CHECKS[:-1]]+[.179275]
            specs.append(dict(law=law, host=h, masses=masses, span=obs['span_days'],
                              constrained=float(q['power_constrained']),
                              blind=float(q['threshold']), known=float(q['target_threshold']),
                              fixed=obs['fixed_score'][h]))
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = args.out/'input.json'
    text = json.dumps(dict(config=cfg, stage=STAGE, seed=SEED, trials=args.n, specs=specs,
                           code=file_digest(__file__), source=doc['code_sha256']),
                      indent=2, sort_keys=True)+'\n'
    if manifest.exists() and manifest.read_text()!=text:
        raise ValueError("Use a new confirmation directory")
    manifest.write_text(text)
    out = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for spec in specs:
            jobs = [(args.data, args.out, cfg, spec, start) for start in range(0, args.n//CHUNK, 2)]
            record = np.concatenate(list(pool.map(run_batch, jobs)), axis=1)
            if record.shape != (len(CHECKS), args.n, len(COLUMNS)):
                raise ValueError('Confirmation count')
            out.extend(table(spec, record))
            print(spec['law'], 'AB'[spec['host']], [r['fraction'] for r in out[-len(CHECKS):]], flush=True)
    tsv(args.results/'confirmation.tsv', out)


if __name__ == '__main__':
    main()
