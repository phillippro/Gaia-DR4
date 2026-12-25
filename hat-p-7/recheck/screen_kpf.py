"""A separate KPF sensitivity experiment using the archived WHFast screen."""
import argparse
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd
import rebound

from compare import check_ic

HERE = Path(__file__).resolve().parent
BATCH = HERE.parent / 'hat-p-7-cascade' / 'batch'
ORBIT_SEED, PHASE_SEED = 914276, 1921219
STEPS = {'main': 0.125, 'half': 0.0625}
COLUMNS = 'j id phase B trigger t0 drift sec'.split()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def draw(posterior):
    """Reproduce the pilot geometry and phase design with a different orbit sample."""
    raw = pd.read_csv(posterior)
    rng = np.random.default_rng(ORBIT_SEED)
    # This file is already an equal-weight resample. Retain repeats.
    indices = rng.choice(len(raw), size=96, replace=True)
    selected = raw.iloc[indices].rename(columns={
        'mass_MJ': 'mass', 'P_year': 'period', 'a_au': 'sma', 'e': 'ecc',
        'omega_star_rad': 'w', 'Mstar_solar': 'star'
    })[['star', 'mass', 'period', 'sma', 'ecc', 'w']].copy()
    selected['source'] = indices
    selected.index = range(96)
    for name in ['phi', 'Mb', 'Mc', 'MB', 'nodeB', 'wB']:
        selected[name] = rng.uniform(0, 2*np.pi, len(selected))
    selected['IB'] = rng.uniform(40, 140, len(selected))
    selected['qc'] = selected.sma * (1-selected.ecc)
    selected['tB'] = 8/(15*np.pi) * (730**3/(selected.period*.15)) * (1-.7**2)**1.5
    a = selected.iloc[50:74].copy()
    if (not np.isfinite(a.to_numpy()).all() or (a[['star','mass','period','sma']] <= 0).any().any()
            or not a.ecc.between(0, 1, inclusive='left').all()):
        raise ValueError('Invalid KPF orbital elements')
    a['id'] = a.index
    ic = a.loc[a.index.repeat(4)].copy()
    ic['phase'] = np.tile(np.arange(4), len(a))
    ic[['Mb','Mc','MB']] = np.random.default_rng(PHASE_SEED).uniform(0, 2*np.pi, (len(ic), 3))
    return ic.reset_index(drop=True), len(raw)


def worker_setup(root):
    # screen.py reads ic.csv at import. Keep writes in this experiment's directory.
    os.chdir(root)
    sys.path.insert(0, str(BATCH))
    import screen
    if Path(screen.__file__).resolve() != BATCH / 'screen.py':
        raise ImportError('Wrong screen module')


def integrate(job):
    import screen
    j = job[0]
    try:
        return screen.run(job), ''
    except (ArithmeticError, rebound.GenericError, rebound.NoParticles,
            rebound.Encounter, rebound.Escape, rebound.Collision, ValueError) as error:
        d = screen.D.iloc[j//2]
        return [j, d.id, d.phase, j%2, 'failed', np.nan, np.nan, np.nan], repr(error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('posterior', type=Path, nargs='?',
                        help='KPF_posterior.csv. Omit to use the saved initial conditions.')
    parser.add_argument('--out', type=Path, default=HERE / 'work')
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    if rebound.__version__ != '4.6.0':
        parser.error('Use rebound==4.6.0 for this version of screen.py')
    if args.workers < 1:
        parser.error('At least one worker is required')
    if args.posterior:
        ic, count = draw(args.posterior)
        raw = ic.to_csv(index=False).encode()
        meta = dict(sample='KPF sensitivity only', file=args.posterior.name, rows=count,
                    sha256=digest(args.posterior), ic_sha256=hashlib.sha256(raw).hexdigest(),
                    orbit_seed=ORBIT_SEED, phase_seed=PHASE_SEED)
    else:
        saved = HERE / 'results'
        meta = json.loads((saved / 'run.json').read_text())
        raw = (saved / 'initial.tsv').read_bytes().replace(b'\t', b',')
        if hashlib.sha256(raw).hexdigest() != meta['ic_sha256']:
            parser.error('Saved initial conditions do not match run.json')
        ic = pd.read_csv(saved / 'initial.tsv', sep='\t')
    check_ic(ic)
    directory = args.out.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    (directory / 'ic.csv').write_bytes(raw)
    meta.update(steps_year=STEPS, python=platform.python_version(), machine=platform.machine(),
                numpy=np.__version__, pandas=pd.__version__, rebound=rebound.__version__,
                screen_sha256=digest(BATCH / 'screen.py'))
    (directory / 'run.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(meta, flush=True)
    with mp.get_context('spawn').Pool(args.workers, worker_setup, (directory,)) as pool:
        for label, dt in STEPS.items():
            folder = directory / label
            folder.mkdir()
            # Queue long integrations first.
            jobs = [(j, dt, label) for j in sorted(range(192), key=lambda j: -ic.qc[j//2])]
            results = []
            for result in pool.imap_unordered(integrate, jobs):
                results.append([*result[0], result[1]])
                if len(results) % 16 == 0:
                    print(label, len(results), 'of 192', flush=True)
            df = pd.DataFrame(results, columns=COLUMNS+['error']).sort_values('j')
            df.to_csv(folder / 'screen.csv', index=False)
            print(df.trigger.value_counts(), flush=True)


if __name__ == '__main__':
    main()
