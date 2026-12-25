"""Replay the imaging pilot and test its 2014 NRM peak against reference stars."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import astropy
import numpy as np
import pandas as pd
import scipy
from scipy.linalg import orth

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / 'HAT-P-7c_analysis'
sys.path.insert(0, str(PILOT))
from cp import tri

TARGET = 'KOI-0002'
REFS = ['KOI-' + n for n in '0044 0137 0984 3194 3663 3891'.split()]


def replay(source):
    """Execute the archived programs without touching their original inputs or tables."""
    files = ['KPF_posterior.csv', 'dwarf', 'keck.csv', 'cal.csv', 'cp.npz']
    files += sorted(p.name for p in source.glob('20*.npy'))
    comparisons = {}
    tables = {}
    with TemporaryDirectory() as folder:
        for name in files:
            shutil.copyfile(source / name, Path(folder) / name)
        for script, name in [('predict.py','sky.csv'), ('aotest.py','ao.csv'), ('testcp.py','grid.csv')]:
            subprocess.run([sys.executable, str(PILOT / script)], cwd=folder, check=True,
                           stdout=subprocess.DEVNULL)
            got = pd.read_csv(Path(folder) / name)
            ref = pd.read_csv(source / name)
            pd.testing.assert_frame_equal(got, ref, check_dtype=False, atol=1e-10, rtol=1e-10)
            diff = (got.select_dtypes('number') - ref.select_dtypes('number')).abs()
            comparisons[name] = dict(rows=len(got), max_abs_difference=float(diff.max().max()))
            tables[name] = got
    hashes = {name: sha256((source / name).read_bytes()).hexdigest()
              for name in files + list(comparisons)}
    return tables, dict(sha256=hashes, checks=comparisons, python=platform.python_version(),
                        numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
                        astropy=astropy.__version__)


def basis():
    """Orthonormal basis for the space of the 84 closure phases of nine holes."""
    pairs = list(combinations(range(9), 2))
    matrix = np.zeros((84, 36))
    for row, (i,j,k) in enumerate(combinations(range(9), 3)):
        matrix[row, [pairs.index(p) for p in ((i,j), (j,k), (i,k))]] = 1, 1, -1
    return orth(matrix)


def fit(obs, refs, key, templates, shrinkage):
    # As in HAT-P-7_NRM_analysis/fit.py. Exclude the test object from calibration.
    controls = [obs[k] for k in refs if k != key]
    means = np.array([v.mean(0) for v in controls])
    noise = np.mean([np.cov(v.T)/len(v) for v in controls], axis=0)
    cov = 0.5 * (np.cov(means.T) + noise)
    scale = np.eye(len(cov)) * np.trace(cov)/len(cov)
    wt = np.linalg.solve((1-shrinkage)*cov + shrinkage*scale, templates.T).T
    return (wt @ (obs[key].mean(0)-means.mean(0))) / np.sum(wt*templates, axis=1)


def analyse(source, grid):
    target = pd.read_csv(source / 'keck.csv', dtype={'koaid':str}).query("object == @TARGET")
    cal = pd.read_csv(source / 'cal.csv', dtype={'koaid':str})
    frames = pd.concat([target, cal], ignore_index=True)
    if (frames.koaid.duplicated().any() or not frames.koaid.str.startswith('N2.20140813.').all()
            or not frames['filter'].eq('Kp + 9holeMsk').all()):
        raise ValueError('Expected unique Keck NIRC2 Kp mask frames from 2014-08-13 UT')
    q = basis()
    if q.shape != (84, 28):
        raise ValueError('Unexpected closure-phase rank')
    obs = {}
    with np.load(source / 'cp.npz', allow_pickle=False) as cp:
        if set(cp.files) != set(frames.object):
            raise ValueError('Phase and manifest objects differ')
        for key, count in frames.groupby('object').size().items():
            values = cp[key]
            if values.shape != (count, 84) or not np.isfinite(values).all():
                raise ValueError(f'Invalid phase data for {key}')
            obs[key] = values @ q
    rot = (target.rotposn + target.parang - target.instangl).mean()
    angle = np.deg2rad(grid.PA.to_numpy() - rot)[:,None,None]
    spatial = tri[:,:,0]*np.cos(angle) - tri[:,:,1]*np.sin(angle)
    templates = -np.sin(spatial * grid.rho.to_numpy()[:,None,None] * 2*np.pi/(512*9.952)).sum(2) @ q
    rows = []

    def record(method, key, flux, omitted=''):
        i = np.argmax(flux)
        def at(r, pa):
            return flux[(grid.rho == r) & (grid.PA == pa)].item()
        rows.append(dict(method=method, object=key, omitted=omitted, peak_mas=grid.rho.iloc[i],
                         peak_deg=grid.PA.iloc[i], peak_pct=100*flux[i],
                         center_pct=100*at(74,250), old_peak_pct=100*at(84,238)))

    for key in [TARGET, *REFS]:
        record('pilot', key, grid['target' if key==TARGET else key].to_numpy())
        for s in [0.25, 0.65, 1.0]:
            record(f'shrink_{s:.2f}', key, fit(obs, REFS, key, templates, s))
    for key in REFS:
        record('omit_one', TARGET, fit(obs, [v for v in REFS if v != key], TARGET, templates, .65), key)
    info = dict(target_frames=len(target), reference_frames=len(cal),
                retained_reference_frames=sum(len(obs[k]) for k in REFS),
                reference_fields=int(cal.object.nunique()), retained_fields=len(REFS),
                rotation_deg=float(rot), rank=q.shape[1])
    return pd.DataFrame(rows), info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    args = parser.parse_args()
    tables, manifest = replay(args.archive)
    result, counts = analyse(args.archive, tables['grid.csv'])
    manifest.update(counts, ao_frames=int(tables['ao.csv'].n.sum()))
    args.out.mkdir(exist_ok=True, parents=True)
    result.to_csv(args.out / 'imaging.tsv', sep='\t', index=False, float_format='%.9g')
    (args.out / 'imaging.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(manifest['checks'], counts)
    print(result[result.object == TARGET].round(4).to_string(index=False))
    for method, group in result[result.method != 'omit_one'].groupby('method'):
        peak = group.loc[group.object == TARGET, 'peak_pct'].item()
        print(method, 'controls >= target', sum(group[group.object != TARGET].peak_pct >= peak))


if __name__ == '__main__':
    main()
