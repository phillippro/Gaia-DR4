"""Importance integration of retained DR4 epochs for physical dark and luminous orbits.

The public profile sampler only initializes a proposal. The final draws are fresh.
No injected orbit, held-out count or fitted group ratio is used as an orbit prior.
"""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp

from audit import INPUT, observed, require
from dr4_epochs import DIRECT
from native import MJ, unpack
from overlap import invert
from real_dr4 import series, corrected
from volume import VOLUME
from volume_catalogue import observed as survey_observed, sample_frame

TAU = 2 * np.pi
LOG_P = np.log(80.0)
LOG_M = np.log(25.0)
VOLUME_Z = LOG_P * 0.9 * TAU
OUTPUT_DRAWS = 2048
PARTS = 2
KERNELS = 48
NU = 4.0
# Save sufficient inputs for later integration of any population law over physical dark draws.
SUMMARY = (
    "proposals",
    "valid",
    "pilot_ess",
    "dark_log",
    "twin_log",
    "dark_ess",
    "twin_ess",
    "dark_max",
    "twin_max",
    "origin_days",
    "discarded",
    "dark_remote",
    "twin_remote",
)


def photo_factor(q):
    """Photocentre radius per fixed period and inferred single-star mass, and its derivative."""
    u = q ** 4
    host = np.cbrt((1.0 + q) / (1.0 + u) ** 0.25)
    b = q / (1.0 + q) - u / (1.0 + u)
    derivative = 1.0 / (1.0 + q) ** 2 - 4.0 * q ** 3 / (1.0 + u) ** 2
    return host * b, host * (derivative + b * (1.0 / (1.0 + q) - q ** 3 / (1.0 + u)) / 3.0)


def jacobians(fm, host):
    """Densities in ln(photocentre amplitude) at fixed period and parallax."""
    mass = invert(fm, host)
    dark = np.where(
        (mass >= 2.0) & (mass < 50.0),
        1.0 / (LOG_M * (1.0 - 2.0 * mass / (3.0 * (host * MJ + mass)))),
        0.0,
    )
    z = np.cbrt(fm / host)
    nodes = np.linspace(1.0, 0.96, 4097)
    y = photo_factor(nodes)[0]
    q = np.interp(z, y, nodes)
    derivative = photo_factor(q)[1]
    twin = np.where(z <= y[-1], z / (0.04 * np.abs(derivative)), 0.0)
    return mass, dark, twin


def weighted_component(base, jac):
    valid = jac > 0
    if not valid.any():
        return -np.inf, 0.0, 0.0, np.zeros(len(jac))
    logw = np.full_like(base, -np.inf)
    logw[valid] = base[valid] + np.log(jac[valid])
    value = logsumexp(logw)
    w = np.exp(logw - value)
    return value, 1.0 / (w @ w), np.max(w), w


def systematic(w, n, rng):
    c = np.cumsum(w)
    return np.searchsorted(c / c[-1], (np.arange(n) + rng.random(n)) / n, side="right")


def wrap(x):
    return (x + np.pi) % TAU - np.pi


def kernels(sample, weights, rng):
    """Local covariance mixture in ln P, e, phase. Kernels cover curvature in long orbits."""
    s = weights > weights.max() * 1.0e-6
    x = sample[s].copy()
    w = weights[s] / weights[s].sum()
    x[:, 0] = -np.log(x[:, 0])
    mean = np.angle(w @ np.exp(1j * x[:, 2]))
    x[:, 2] = wrap(x[:, 2] - mean)
    center = x[systematic(w, KERNELS, rng)]
    v = x - w @ x
    jitter = np.diag([1.0e-16, 1.0e-14, 1.0e-14])
    cov = (v * w[:, None]).T @ v + jitter
    dist = (x[None, :, :] - center[:, None, :]) @ np.linalg.inv(np.linalg.cholesky(cov)).T
    logw = -0.75 * np.sum(dist ** 2, axis=-1) + np.log(w)
    loc = np.exp(logw - logsumexp(logw, axis=1)[:, None])
    delta = x[None, :, :] - (loc @ x)[:, None, :]
    local = delta.transpose(0, 2, 1) @ (delta * loc[:, :, None])
    # Student-t scale matrices. A global term keeps very small clusters usable.
    chol = np.linalg.cholesky(1.35 * local + 0.06 * cov + jitter)
    center[:, 2] += mean
    return center, chol


def propose(centers, L, n, rng):
    """Part uniform defense and part local Student t. Rejected draws retain their normalizing vote."""
    from gaiamock.dr4 import long_period as lp

    nb = n // 8
    nc = n - nb
    choose = rng.integers(len(centers), size=nc)
    t = rng.standard_normal((nc, 3)) * np.sqrt(NU / rng.chisquare(NU, nc))[:, None]
    offset = (L[choose] @ t[:, :, None])[:, :, 0]
    local = centers[choose] + offset
    # Restrict each angular displacement to its principal interval without redrawing.
    # The circular mixture density uses only its nearest copy, as in lp._tkde.
    local = local[np.abs(offset[:, 2]) < np.pi]
    uniform = rng.uniform([np.log(100.0), 0.0, 0.0], [np.log(8000.0), 0.9, TAU], size=(nb, 3))
    z = np.vstack((uniform, local))
    keep = (
        (z[:, 0] >= np.log(100.0)) & (z[:, 0] < np.log(8000.0)) & (z[:, 1] >= 0) & (z[:, 1] < 0.9)
    )
    z = z[keep]
    z[:, 2] %= TAU
    assert lp.NU == NU
    Li, ld = lp._prep(L)
    density = np.concatenate(
        [lp._tkde(a, centers, Li, ld) for a in np.array_split(z, 1 + len(z) // 512)]
    )
    q = nb / VOLUME_Z + nc * density
    require(np.isfinite(q).all() and (q > 0).all(), "Invalid marginalization proposal")
    # Expected total density q already includes the number of attempted draws.
    return z, np.log(q)


def linear_setup(arr):
    t, psi, pf, y, error = arr[:5]
    s, c = np.sin(psi) / error, np.cos(psi) / error
    base = np.column_stack(
        [s, t * s, c, t * c, pf / error] + ([] if len(arr) == 5 else [arr[5] / error])
    )
    u, r = np.linalg.qr(base)
    invrow = np.linalg.inv(r)[4]
    y0 = u.T @ (y / error)
    resid = y / error - u @ y0
    return t, s, c, u, invrow, y0, resid


def projected(data, z):
    """Orthogonalize the four orbital columns against the common nuisance coordinates."""
    from gaiamock.dr4 import long_period as lp

    t, s, c, u, invrow, y0, resid = data
    p, e, phi = np.exp(z[:, 0, None]), z[:, 1, None], z[:, 2, None]
    E = lp._kepler(TAU * 365.25 * t[None, :] / p - phi, e)
    X, Y = np.cos(E) - e, np.sqrt(1.0 - e * e) * np.sin(E)
    coeff = np.stack([X * s, Y * s, X * c, Y * c], axis=2)
    cross = u.T @ coeff
    # The determinant of the nuisance QR factor is common to all models.
    v, r = np.linalg.qr(coeff - u @ cross)
    loc = v.transpose(0, 2, 1) @ resid
    return r, loc, cross


def check_solution(data, th, fit):
    """Verify coefficient order, parallax and likelihood before any sampling."""
    z = np.array([[np.log(th[5]), th[6], th[7]]])
    r, loc, cross = projected(data, z)
    beta = np.linalg.solve(r[0], loc[0])
    _, _, _, _, row, y0, err = data
    np.testing.assert_allclose(beta, th[[9, 11, 8, 10]], rtol=5.0e-4, atol=5.0e-6)
    np.testing.assert_allclose(row @ (y0 - cross[0] @ beta), th[2], rtol=2.0e-5, atol=1.0e-6)
    np.testing.assert_allclose(
        err @ err - loc[0] @ loc[0], fit.chi2_orbit, rtol=1.0e-5, atol=2.0e-4
    )


def line_of_sight(A, B, F, G, amp):
    """Complete the two perpendicular sky-projected axes, up to the common node sign."""
    # Work from the longer of the missing components to avoid dividing by zero.
    a2 = amp ** 2
    c2 = np.maximum(0.0, a2 - A * A - B * B)
    h2 = np.maximum(0.0, a2 - F * F - G * G)
    minus = -(A * F + B * G)
    main = np.sqrt(np.maximum(c2, h2))
    other = np.divide(minus, main, out=np.zeros_like(minus), where=main > 0.0)
    C = np.where(c2 >= h2, main, other)
    H = np.where(c2 >= h2, other, main)
    require(
        np.allclose((C * C + A * A + B * B) / a2, 1.0, rtol=1.0e-8)
        and np.allclose((H * H + F * F + G * G) / a2, 1.0, rtol=1.0e-8),
        "Orientation failed",
    )
    return C, H


def sample_linear(data, z, rng, bias, collect=None):
    """Integrate nuisance positions and draw the remaining amplitudes by a projected QR solve."""
    _, _, _, _, row, y0, _ = data
    r, loc, cross = projected(data, z)
    coef = np.linalg.solve(r, (loc + rng.standard_normal(loc.shape))[:, :, None])
    parallax = (
        (y0 - (cross @ coef)[:, :, 0]) @ row
        + np.linalg.norm(row) * rng.standard_normal(len(z))
        - bias
    )
    B, G, A, F = coef[:, :, 0].T
    # Largest singular value is a_0, ratio of singular values is |cos i|.
    s = np.linalg.svd(np.stack([A, F, B, G], axis=1).reshape(-1, 2, 2), compute_uv=False)
    amp = s[:, 0]
    sin2 = 1.0 - (s[:, 1] / amp) ** 2
    require(np.all(sin2 > 0.0) and np.all(amp > 0.0), "Degenerate orientation draw")
    # The two angular copies and the uniform pole and angles cancel the four
    # extra Gaussian normalizations. ln P, e and phase have volume VOLUME_Z.
    det = np.log(np.abs(r.diagonal(axis1=1, axis2=2))).sum(1)
    logb = (
        0.5 * np.sum(loc ** 2, axis=1) - det - 4.0 * np.log(amp) - np.log(sin2) - np.log(VOLUME_Z)
    )
    if collect is not None:
        collect.append(np.column_stack(line_of_sight(A, B, F, G, amp)))
    return parallax, amp, logb


def proposal(arr, th, chi2, rng):
    """Initialize using the official fit and adaptive sampler on the broad simulation domain."""
    from gaiamock.dr4 import long_period as lp
    from gaiamock.dr4.catalog import c_funcs

    p, e, phi = th[5:8]
    save = lp.P_RANGE
    try:
        lp.P_RANGE = (100.0, 8000.0)
        z, w, ess, _ = lp.draw(arr, p, phi % TAU, e, chi2, rng, c_funcs())
    finally:
        lp.P_RANGE = save
    return kernels(z, w, rng), ess


def one_estimate(sid, rep, data, arr, fit, th, hosts, attempts, collect=None):
    rng = np.random.default_rng([2026122452, int(sid), rep])
    pilot, ess = proposal(arr, th, fit.chi2_orbit, rng)
    z, logq = propose(*pilot, attempts, rng)
    extra = [] if collect is not None else None
    raw = np.vstack(
        [
            np.stack(sample_linear(data, a, rng, fit.parallax_bias_mas, extra), axis=1)
            for a in np.array_split(z, 1 + len(z) // 192)
        ]
    )
    pos = (raw[:, 0] > 0.0) & np.isfinite(raw).all(1)
    z, raw, logq = z[pos], raw[pos], logq[pos]
    p, e = np.exp(z[:, 0]), z[:, 1]
    fm = (raw[:, 1] / raw[:, 0]) ** 3 / (p / 365.25) ** 2
    if collect is not None:
        side = np.column_stack([z[:, 2], np.vstack(extra)[pos] / raw[:, 0, None]])
    base = raw[:, 2] - logq
    posterior, stats = [], []
    for h in hosts:
        mass, dark, twin = jacobians(fm, h)
        a, ka, ma, wa = weighted_component(base, dark)
        b, kb, mb, wb = weighted_component(base, twin)
        require(np.isfinite(a) and np.isfinite(base).all(), "No dark-orbit overlap for " + str(sid))
        idx = systematic(wa, OUTPUT_DRAWS, rng)
        posterior.append(np.stack([p[idx], e[idx], mass[idx]]).astype("f4"))
        if collect is not None:
            collect.append(side[idx].T.astype("f4"))
        remote = np.abs(np.log(p / fit.period_days)) > np.log(1.5)
        stats.append(
            [
                attempts,
                len(z),
                ess,
                a,
                b,
                ka,
                kb,
                ma,
                mb,
                fit.period_days,
                attempts - len(z),
                wa[remote].sum(),
                wb[remote].sum(),
            ]
        )
    return np.stack(posterior), np.array(stats)


def one(sid, g, a, fit, hosts, attempts):
    import gaiamock.dr4 as dr

    require(fit.admitted and fit.bits == 0, "Unexpected warning bits")
    arr = series(a)
    th, _ = unpack(fit.solution)
    arr[3] = corrected(g, arr, fit.perspective_corrected)
    arr[4] = arr[4] * fit.k
    template = dr.field_template(arr[0], arr[5], g.bp_rp)
    good = np.unpackbits(np.frombuffer(fit.keep, dtype=np.uint8), count=len(a)).astype(bool)
    data = arr[:5] + ([template] if fit.template else [])
    kept = [np.ascontiguousarray(v[good], dtype=np.float64) for v in data]
    base = linear_setup(kept)
    check_solution(base, th, fit)
    results = [one_estimate(sid, j, base, kept, fit, th, hosts, attempts) for j in range(PARTS)]
    return {
        k: np.stack([r[j] for r in results], axis=1) for j, k in enumerate(("draws", "metrics"))
    }


def stars():
    a = observed().set_index("source_id")
    b = survey_observed(sample_frame()[0]).set_index("source_id")
    require(len(a.index.intersection(b.index)) == 300, "Changed overlap of measured lists")
    return pd.DataFrame({"target": a.host_msun, "survey": b.host_msun}).sort_index()


def output_name(folder):
    return folder / "physical"


def create(work, folder, attempts, example):
    import gaiamock as gm

    require(gm.__version__ == "1.1.0", "Use the pinned gaiamock release")
    h = stars()
    sub = h[h.target.notna()].iloc[:example] if example else h
    collected = []
    digest = sha256(Path(__file__).read_bytes() + str(attempts).encode())
    for name in ("target", "edge", "wide", "surveyextra"):
        if example and name != "target":
            continue
        root = VOLUME if name == "surveyextra" else DIRECT
        paths = [
            root / (name + "_" + k) for k in ("real.parquet", "epochs.parquet", "source.csv.gz")
        ]
        for p in paths:
            digest.update(p.read_bytes())
        path = work / (name + "_" + digest.hexdigest()[:16])
        path.mkdir(parents=True, exist_ok=True)
        rec = pd.read_parquet(paths[0]).set_index("source_id")
        ids = sub.index.intersection(rec.index)
        ep = pd.read_parquet(paths[1]).groupby("source_id")
        g = pd.read_csv(paths[2], index_col="source_id", float_precision="round_trip")
        for sid in ids:
            star = h.loc[sid].dropna()
            key = path / (str(sid) + ".npz")
            if not key.exists():
                try:
                    res = one(
                        sid, g.loc[sid], ep.get_group(sid), rec.loc[sid], star.values, attempts
                    )
                except Exception:
                    print("Failed to integrate", sid, flush=True)
                    raise
                tmp = key.with_suffix(".temp.npz")
                np.savez_compressed(
                    tmp, host=star.values, design=star.index.to_numpy(dtype="U8"), **res
                )
                os.replace(tmp, key)
            with np.load(key, allow_pickle=False) as z:
                np.testing.assert_array_equal(z["host"], star.values)
                np.testing.assert_array_equal(z["design"], star.index.to_numpy())
                m = z["metrics"]
                if example or len(collected) % 20 == 0:
                    print(
                        len(collected) + 1,
                        sid,
                        "ESS dark/twins",
                        np.round(m[0, :, 5:7], 1).tolist(),
                        "dLog Z",
                        np.round(m[0, 1, 3:5] - m[0, 0, 3:5], 3).tolist(),
                        flush=True,
                    )
            collected.append((sid, key))
        sub = sub.drop(ids)
    require(len(sub) == 0, "Missing selected sources")
    if example:
        return
    require(len(collected) == len(h) == 609, "Changed source count")
    dest = output_name(folder)
    dest.mkdir(exist_ok=True, parents=True)
    for tag in ("target", "survey"):
        ids = h.index[h[tag].notna()]
        paths = dict(collected)
        draws, stats = [], []
        for sid in ids:
            with np.load(paths[sid], allow_pickle=False) as z:
                index = np.flatnonzero(z["design"] == tag).item()
                draws.append(z["draws"][index])
                stats.append(z["metrics"][index])
        np.savez_compressed(
            dest / (tag + ".npz"),
            source_id=ids.to_numpy(),
            host=h[tag].loc[ids].to_numpy(),
            draws=np.stack(draws),
            metrics=np.stack(stats),
            fields=np.array(SUMMARY),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT)
    p.add_argument("--attempts", type=int, default=8192)
    p.add_argument("--example", type=int, default=0)
    a = p.parse_args()
    create(a.work, a.folder, a.attempts, a.example)
