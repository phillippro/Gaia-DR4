"""Gaia-only joint draws and Hipparcos motion predictions. No HGCA weight enters the fit."""
import argparse
from hashlib import sha256
import os
from pathlib import Path

import numpy as np
import pandas as pd

from audit import require
from baseline_inputs import BASE, SETS, saved
from native import unpack
from orbit_integrals import (
    VOLUME_Z,
    PARTS,
    TAU,
    linear_setup,
    projected,
    proposal,
    propose,
    check_solution,
    jacobians,
)
from real_dr4 import series, corrected

YEARS = 2017.5
ATTEMPTS = 16384
WIDE = 1898472649751867264
REFINED = (1311144290157560576, 1385293808145621504)
COLUMNS = ("days", "ecc", "fm", "log_amplitude", "east", "north", "instant_east", "instant_north")


def reference(h):
    """Implied earlier position/L, in mas/yr. The EDR3 endpoint cancels to first order."""
    t = np.array([h.epoch_ra_gaia, h.epoch_dec_gaia])
    s = np.array([h.epoch_ra_hip, h.epoch_dec_hip])
    T = t - s
    L = YEARS - s
    r = np.cos(np.deg2rad(h.dec0))
    da = (h.gaia_ra - h.ra0 + 180.0) % 360.0 - 180.0
    x = np.array([r * da, h.gaia_dec - h.dec0]) * 3600000.0
    rate = np.array([h.pmra_hg, h.pmdec_hg])
    sig = T / L * np.array([h.pmra_hg_error, h.pmdec_hg_error])
    rho = h.pmra_pmdec_hg
    cov = np.outer(sig, sig) * np.array([[1.0, rho], [rho, 1.0]])
    return (x - T * rate) / L, L, cov


def hip_projection(h, scans):
    """Weighted five-parameter position response at the two central epochs in HGCA."""
    t = scans.epoch.to_numpy()
    c, s, pf, sigma = [scans[k].to_numpy() for k in ("cpsi", "spsi", "pf", "sres")]
    P = np.column_stack((c, s, t * c, t * s, pf))
    U, R = np.linalg.qr(P / sigma[:, None])
    z = np.linalg.solve(R, U.T / sigma)
    H = np.array(
        [
            [1.0, 0.0, h.epoch_ra_hip - 1991.25, 0.0, 0.0],
            [0.0, 1.0, 0.0, h.epoch_dec_hip - 1991.25, 0.0],
        ]
    )
    B = H @ z
    np.testing.assert_allclose(B @ P, H, atol=2.0e-11)
    return 1991.25 + t - YEARS, c, s, B


def displacement(z, beta, t):
    from gaiamock.dr4 import long_period as lp

    eccentricity = z[:, 1, None]
    phase = TAU * (365.25 * t[None, :]) / np.exp(z[:, 0, None]) - z[:, 2, None]
    E = lp._kepler(phase, eccentricity)
    u = np.cos(E) - eccentricity
    v = np.sqrt(1.0 - eccentricity ** 2) * np.sin(E)
    return u * beta[:, 0, None] + v * beta[:, 1, None], u * beta[:, 2, None] + v * beta[:, 3, None]


def predicted(z, beta, x, www):
    h, L, cov, proj = www
    t, c, s, B = proj
    east, north = displacement(z, beta, t)
    o = (c * east + s * north) @ B.T
    a, d = displacement(z, beta, -L)
    instantaneous = np.column_stack([a[:, 0], d[:, 1]])
    # Gaia nuisance coordinates are in the order RA, PMRA, Dec, PMDec, parallax.
    base = x[:, [0, 2]] / L - x[:, [1, 3]] - h
    return base + o / L, base + instantaneous / L


def nuisance(arr):
    t, psi, pf, y, err = arr[:5]
    s, c = np.sin(psi) / err, np.cos(psi) / err
    A = np.column_stack([s, t * s, c, t * c, pf / err] + ([] if len(arr) == 5 else [arr[5] / err]))
    u, r = np.linalg.qr(A)
    return np.linalg.inv(r)


def single(data, R, www):
    pos, L, cov, proj = www
    v = np.zeros((2, R.shape[0]))
    v[0, 0:2] = [1.0 / L[0], -1.0]
    v[1, 2:4] = [1.0 / L[1], -1.0]
    m = v @ R
    return m @ data[5] - pos, m @ m.T


def evaluate(data, R, www, z, rng, bias):
    r, loc, cross = projected(data, z)
    beta = np.linalg.solve(r, (loc + rng.standard_normal(loc.shape))[:, :, None])[:, :, 0]
    nr = data[5][None, :] - (cross @ beta[:, :, None])[:, :, 0]
    sol = (nr + rng.standard_normal(nr.shape)) @ R.T
    amplitude = np.linalg.svd(beta.reshape(-1, 2, 2), compute_uv=False)
    big = amplitude[:, 0]
    sintwo = 1.0 - (amplitude[:, 1] / big) ** 2
    require(sintwo.min() > 0 and big.min() > 0, "Bad astrometric angle")
    det = np.log(abs(r.diagonal(axis1=1, axis2=2))).sum(1)
    logw = 0.5 * (loc * loc).sum(1) - det - 4.0 * np.log(big) - np.log(sintwo) - np.log(VOLUME_Z)
    period = np.exp(z[:, 0])
    parallax = sol[:, 4] - bias
    fm = (big / parallax) ** 3 / (period / 365.25) ** 2
    u, v = predicted(z, beta, sol, www)
    return np.column_stack((period, z[:, 1], fm, logw, u, v))


def one(sid, h, hip, fit, g, epochs, attempts, seed_offset=0):
    import gaiamock.dr4 as dr

    require(fit.admitted and fit.bits == 0, "Unexpected refit")
    a = series(epochs)
    a[3] = corrected(g, a, fit.perspective_corrected)
    a[4] = a[4] * fit.k
    tem = dr.field_template(a[0], a[5], g.bp_rp)
    good = np.unpackbits(np.frombuffer(fit.keep, dtype=np.uint8), count=len(epochs)).astype(bool)
    arr = [
        np.ascontiguousarray(v[good], dtype=float) for v in a[:5] + ([tem] if fit.template else [])
    ]
    th, _ = unpack(fit.solution)
    data = linear_setup(arr)
    R = nuisance(arr)
    np.testing.assert_allclose(R[4], data[4], atol=2.0e-11)
    check_solution(data, th, fit)
    www = reference(h) + (hip_projection(h, hip),)
    dp, V = single(data, R, www)
    best = np.array([[np.log(th[5]), th[6], th[7]]])
    coef = th[[9, 11, 8, 10]][None, :]
    bestpos = th[[0, 3, 1, 4]][None, :]
    qp, ip = predicted(best, coef, bestpos, www)
    nominal = www[2] + np.eye(2) * 0.05 ** 2
    check = qp[0] @ np.linalg.solve(nominal, qp[0])
    null = dp @ np.linalg.solve(nominal + V, dp)
    summary = [
        sid,
        int(h.hip_id),
        attempts,
        th[5],
        fit.fit_mj,
        *qp[0],
        *ip[0],
        *dp,
        V[0, 0],
        V[0, 1],
        V[1, 1],
        check,
        null,
    ]
    hosts = [v for v in (h.target, h.survey) if np.isfinite(v)]
    record = {}
    for run in range(PARTS):
        rng = np.random.default_rng([2026122455, int(sid), run + seed_offset])
        pilot, ess = proposal(arr, th, fit.chi2_orbit, rng)
        z, logq = propose(*pilot, attempts, rng)
        samples = np.vstack(
            [
                evaluate(data, R, www, k, rng, fit.parallax_bias_mas)
                for k in np.array_split(z, 1 + len(z) // 192)
            ]
        )
        samples[:, 3] -= logq
        # Keep one common numerical origin per run, restoring it before combining runs.
        keep = np.zeros(len(samples), bool)
        pos = samples[:, 2] > 0.0
        for host in hosts:
            keep[pos] |= jacobians(samples[pos, 2], host)[1] > 0.0
        use = samples[keep]
        offset = use[:, 3].max()
        use[:, 3] -= offset
        # Only discard negligible weights. Bound the total discarded dark prior weight.
        require(np.isfinite(use).all(), "Non-finite retained draw")
        keep = use[:, 3] > -200.0
        record["run" + str(run)] = use[keep].astype("f4")
        summary.extend([ess, len(z), keep.sum(), offset])
    labels = (
        "source_id hip_id proposals best_days local_mass_mj best_east best_north instant_east "
        "instant_north single_east single_north var_east cov var_north best_q single_q"
    ).split()
    labels += [
        "run" + str(i) + "_" + k
        for i in range(PARTS)
        for k in ("pilot", "total", "saved", "origin")
    ]
    require(len(labels) == len(summary), "Incorrect stored metadata")
    record["labels"] = np.array(labels)
    record["values"] = np.array([str(x) for x in summary])
    return record


def run(work, folder, only, attempts, refine=False):
    import gaiamock as gm

    require(gm.__version__ == "1.1.0", "Unexpected fitter")
    d, a = saved(folder)
    if refine:
        d = d.loc[list(REFINED)]
    digest = sha256()
    for path in [
        Path(__file__),
        Path("baseline_inputs.py"),
        Path("orbit_integrals.py"),
        folder / "matches.tsv",
        folder / "hip.tsv",
        INPUT_ROOT / "gaiamock_blobs.tsv",
    ]:
        digest.update(path.read_bytes())
    record = {}
    stats = []
    for root, name in SETS:
        dat = d[d.archive == name]
        if not len(dat):
            continue
        paths = [
            root / (name + suffix)
            for suffix in ("_epochs.parquet", "_source.csv.gz", "_real.parquet")
        ]
        for p in paths:
            digest.update(p.read_bytes())
        ep = pd.read_parquet(paths[0]).groupby("source_id")
        g = pd.read_csv(paths[1], index_col="source_id", float_precision="round_trip")
        fits = pd.read_parquet(paths[2]).set_index("source_id")
        for sid, h in dat.iterrows():
            if only and sid != only:
                continue
            n = 131072 if refine else attempts * (4 if sid == WIDE else 1)
            file = work / (digest.hexdigest()[:10] + "_" + str(sid) + "_" + str(n) + ".npz")
            file.parent.mkdir(parents=True, exist_ok=True)
            if not file.exists():
                z = one(
                    sid,
                    h,
                    a[a.hip_id == h.hip_id],
                    fits.loc[sid],
                    g.loc[sid],
                    ep.get_group(sid),
                    n,
                    21 if refine else 0,
                )
                tmp = file.with_suffix(".part.npz")
                np.savez_compressed(tmp, **z)
                os.replace(tmp, file)
            with np.load(file, allow_pickle=False) as z:
                r = dict(zip(z["labels"].tolist(), z["values"].tolist()))
                require(int(r["source_id"]) == sid, "Bad orbit cache")
                stats.append(r)
                print(
                    len(stats),
                    sid,
                    "HIP",
                    r["hip_id"],
                    "q",
                    round(float(r["best_q"]), 3),
                    "single",
                    round(float(r["single_q"]), 3),
                    flush=True,
                )
                for j in range(PARTS):
                    record[str(sid) + "_" + str(j)] = z["run" + str(j)]
    if only:
        require(len(stats) == 1, "Unknown source")
        return
    require(len(stats) == len(d), "Missing predictions")
    prefix = "refined_" if refine else ""
    pd.DataFrame(stats).to_csv(folder / (prefix + "calculation.tsv"), sep="\t", index=False)
    np.savez_compressed(folder / (prefix + "projection.npz"), columns=np.array(COLUMNS), **record)


INPUT_ROOT = BASE.parent

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", required=True, type=Path)
    p.add_argument("--folder", type=Path, default=BASE)
    p.add_argument("--only", type=int)
    p.add_argument("--attempts", type=int, default=ATTEMPTS)
    p.add_argument("--refine", action="store_true")
    args = p.parse_args()
    run(args.work, args.folder, args.only, args.attempts, args.refine)
