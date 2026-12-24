"""Optional consistency screen using local, preprocessed PEXO HD10700 velocities.

This is not a joint orbit fit. Raw RVs and derived results stay outside the
published Gaia outputs. Assumes JD-like times in days and RV and eRV in m/s.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd
from data import Epochs, YEAR, orbit, solve
from observations import FOLLOWUP, save

SETS = ('APF', 'HARPSpre', 'HARPSpost', 'KECK', 'PFS')


def implied(s, p, method, offset):
    b, _, _, ys = s.reduce()
    h = np.c_[s.h, np.ones(len(s.ids))] if offset else s.h
    coeff = solve(np.c_[h, orbit(s.time, s.h, p)], ys[method])
    major, minor = np.linalg.svd(coeff[-4:].reshape(2,2), compute_uv=False)
    plx = b[4]+coeff[4]
    # Only if the photocentre is the primary of a dark-companion circular orbit.
    return 2*np.pi*4740.47046 * YEAR/p * np.sqrt(major**2-minor**2)/plx


def series(rv):
    frames, metadata = [], []
    for name in SETS:
        path = rv/f'HD10700_{name}bin.rv'
        d = pd.read_csv(path, sep=r'\s+')
        if list(d.columns) != ['tauE','RV','eRV'] or not np.isfinite(d.to_numpy()).all():
            raise ValueError(f'Bad headers or nonfinite data in {path.name}')
        if d.tauE.min()<2400000 or (d.eRV<=0).any() or d.tauE.duplicated().any():
            raise ValueError(f'Check input units and epochs in {path.name}')
        metadata.append(dict(file=path.name, n=len(d), first=d.tauE.min(), last=d.tauE.max(),
                             sha256=sha256(path.read_bytes()).hexdigest()))
        frames.append(d.assign(instrument=name))
    return pd.concat(frames, ignore_index=True), metadata


def fit(d, p, jitter=1.):
    t = (d.tauE.to_numpy()-2455000)/YEAR
    z = pd.get_dummies(d.instrument).to_numpy(float)
    base = np.c_[z, z*t[:, None]]
    phase = 2*np.pi*YEAR/p*t
    x = np.c_[base, np.cos(phase), np.sin(phase)]
    w = (d.eRV.to_numpy()**2+jitter**2)**-.5
    beta = solve(x*w[:,None], d.RV.to_numpy()*w)
    return np.linalg.norm(beta[-2:])


def run(folder, rv, out):
    d, meta = series(rv)
    out.mkdir(exist_ok=True, parents=True)
    save(out, 'rv_inputs', meta)
    star = Epochs(folder/'astro.csv')
    rows = []
    for period in (FOLLOWUP, 385.2):
        for label in ['all'] + list(SETS):
            f = d if label == 'all' else d[d.instrument != label]
            rows.append(dict(period_d=period, omit='none' if label == 'all' else label, n=len(f),
                             **{f'K_rv_floor{j}':fit(f,period,j) for j in [0,1,2]},
                             **{f'K_dark_{method}_offset{int(off)}':implied(star, period, method, off)
                                for method in ['median','weighted'] for off in (False, True)}))
    save(out, 'rv_screen', rows)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('rv_directory', type=Path)
    parser.add_argument('--data', type=Path, default=Path('work'))
    args = parser.parse_args()
    run(args.data, args.rv_directory, args.data/'rv')
