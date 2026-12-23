"""Diagnostic comparing published NSS template, sky arcs and Gaia RV drift.

Use 'python check_nss.py PATH_TO_REFIT34'. Only the main two IDs are used.
This script does not contribute additional data to any orbital fit.
"""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
ONE = '3675257498632709248'
TWO = '1956818887114347904'
KY = 4.740470463  # km/s per au/year
D = 365.25
REF = 2457936.875


def query_nss():
    """Return the numeric columns of the frozen ESA DR4 astrometric orbit."""
    with (HERE / 'nss_nominal.csv').open() as f:
        row = next(csv.DictReader(f))
    assert row['source_id'] == ONE and row['solution_type'] == 'Orbital'
    return {k: float(v) for k, v in row.items()
            if k not in ('source_id', 'solution_type', 'solution_id')}


def template(t, nss):
    """East/north photocentre offset (mas) and signed RV basis per unit K."""
    i, w, node = np.radians([nss[k] for k in (
        'inclination', 'arg_periastron', 'pos_ascending_node')])
    e, a = nss['eccentricity'], nss['semi_major_axis']
    c, s = np.cos, np.sin
    M = 2 * np.pi * (D * t - nss['t_periastron']) / nss['period']
    E = M.copy()
    for _ in range(10):
        E -= (E - e*s(E) - M) / (1 - e*c(E))
    np.testing.assert_allclose(E - e*s(E), M, atol=2.e-12)
    X, Y = c(E) - e, np.sqrt(1 - e*e)*s(E)
    u, v = X*c(w) - Y*s(w), X*s(w) + Y*c(w)
    east = a*(u*s(node) + v*c(node)*c(i))
    north = a*(u*c(node) - v*s(node)*c(i))
    rv = ((1 - e*e)*c(w)*c(E) - np.sqrt(1 - e*e)*s(w)*s(E)) / (1 - e*c(E))
    return east, north, rv


def fit(whiten, h, y):
    design, obs = whiten @ h, whiten @ y
    q, _, rank, _ = np.linalg.lstsq(design, obs, rcond=None)
    assert rank == h.shape[1]
    cov = np.linalg.inv(design.T @ design)
    return q, cov, np.sum((obs - design @ q)**2)


def one(sid, entry, ref, velocities, nss, rho, branch):
    meta = entry['metadata']
    plx = meta['parallax'] - meta['tentative_parallax_bias']
    t, p, f, y, sigma, tid = [np.asarray(entry['epochs'][k]) for k in
                             ('t_ast_yr', 'psi', 'plx_factor', 'ast_obs',
                              'ast_err', 'transit_id')]
    sigma = sigma * entry['summary']['k']
    field = np.array([ref[sid, v] for v in tid])
    s, c = np.sin(p), np.cos(p)
    base = np.column_stack([s, c, t*s, t*c, f, np.sin(3*p), np.cos(3*p), field])
    quad = np.column_stack([base, 0.5*t*t*s, 0.5*t*t*c])
    cubic = np.column_stack([quad, t**3/6*s, t**3/6*c])
    group = np.cumsum(np.r_[0, np.diff(t) > 0.3/D])
    W = np.linalg.inv(np.linalg.cholesky(np.diag((1-rho)*sigma**2)
        + rho*(group[:, None] == group)*np.outer(sigma, sigma)))
    rv = [r for r in velocities if r['source_id'] == sid and r['instrument'] == 'GaiaRVS']
    rt, v, err = np.array([[float(r[k]) for k in ('tcb_jd', 'rv_kms', 'err_kms')]
                          for r in rv]).T
    rt = (rt - REF)/D
    wr = np.diag(1/np.hypot(err, 0.30))
    m2 = k = np.nan
    if branch:
        assert sid == ONE
        east, north, _ = template(t, nss)
        y = y - east*s - north*c
        a = nss['semi_major_axis']/plx
        period = nss['period']/D
        k = (2*np.pi*a/period * KY * np.sin(np.radians(nss['inclination']))
             / np.sqrt(1 - nss['eccentricity']**2))
        v = v - branch * k * template(rt, nss)[2]
        m2 = brentq(lambda m: m**3/(m + 1.10)**2 - a**3/period**2, .0001, 1)
    sky_q, cov_q, c2q = fit(W, quad, y)
    c2l = fit(W, base, y)[2]
    c2c = fit(W, cubic, y)[2]
    rv_q, rv_cov, rv_c2 = fit(wr, np.column_stack([np.ones(len(rt)), rt]), v)
    rv_0 = fit(wr, np.ones((len(rt), 1)), v)[2]
    axy, acov = sky_q[-2:], cov_q[-2:, -2:]
    a_perp_bound = np.linalg.norm(axy) + np.sqrt(chi2.ppf(.95, 2)*np.linalg.eigvalsh(acov)[-1])
    a_los_mas = abs(rv_q[-1])*plx/KY
    return dict(source_id=sid, rho=rho, fixed_nss_rv_sign=branch, nAL=len(t), nRVS=len(rt),
                parallax_corrected_mas=plx, nominal_dark_M2_Msun=m2, nominal_dark_K_kms=k,
                AL_uniform_chi2=c2l, AL_quad_chi2=c2q, AL_cubic_chi2=c2c,
                acc_ra_mas_yr2=axy[0], acc_dec_mas_yr2=axy[1],
                acc_ra_se=np.sqrt(acov[0, 0]), acc_dec_se=np.sqrt(acov[1, 1]),
                rv_constant_chi2=rv_0, rv_line_chi2=rv_c2,
                slope_kms_yr=rv_q[-1], slope_se=np.sqrt(rv_cov[-1, -1]),
                acc_los_equiv_mas_yr2=a_los_mas,
                acc_sky_ellipse_bound_mas_yr2=a_perp_bound,
                geom_angle_deg=np.degrees(np.arctan2(np.linalg.norm(axy), a_los_mas)),
                geom_angle_bound_deg=np.degrees(np.arctan2(a_perp_bound, a_los_mas)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('--out', type=Path, default=Path('nss_test.csv'))
    args = parser.parse_args()
    with gzip.open(args.data/'epoch.json.gz', 'rt') as f:
        data = json.load(f)
    with (args.data/'common_mode.csv').open() as f:
        ref = {(r['source_id'], int(r['transit_id'])):float(r['T_mas']) for r in csv.DictReader(f)}
    with (args.data/'spectroscopy'/'rv_epochs.csv').open() as f:
        velocities = list(csv.DictReader(f))
    nss = query_nss()
    out = [one(sid, data[sid], ref, velocities, nss, rho, branch)
           for rho in (.25, 0.) for sid in (ONE, TWO)
           for branch in ((0, 1, -1) if sid == ONE else (0,))]
    with args.out.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=out[0].keys())
        w.writeheader()
        for row in out:
            w.writerow({k: f'{v:.9g}' if isinstance(v, float) and np.isfinite(v)
                        else ('' if isinstance(v, float) else v) for k, v in row.items()})


if __name__ == '__main__':
    main()
