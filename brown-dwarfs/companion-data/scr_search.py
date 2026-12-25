"""Tangent-space 10–300 d B-only search using the two Gaia sources plus images.

A single four-column signal moves B's Gaia abscissa and each image B-A vector.
The null fit is the Kepler binary. Simulations repeat the complete trial grid.
"""
import numpy as np
from scipy.stats import ncx2

from inventory import read, save
from orbits import TAU, alpha, calc_mass, xy
from scr_analysis import VARIANTS
from scr_cap import update
from scr_orbit import Pair, records

NAME = "joint"
N = 1999
SEED = 18456357
HOST = 45.0
PLX = 249.6548904


def setup(label):
    items = read("results/scr_binary.csv")
    row = next(r for r in items if r["variant"] == label)
    h = [float(row[k]) for k in ("period_yr", "ecc", "tp", "q")]
    m = Pair(records(), **dict(VARIANTS)[label])
    r = m.fit(h)
    assert r["ok"] and abs(r["chi"] - float(row["chi2"])) < 1.0e-4
    return m, r


def project(m, r):
    ids = np.flatnonzero(m.host)
    sel = m.white(np.eye(len(m.t))[:, ids])
    q = m.tangent(r)
    res = sel - q @ (q.T @ sel)
    old = np.r_[np.zeros(m.ng, dtype=bool), np.tile([r["mode"] == "published" for r in m.im], 2)]
    return res, m.t[ids], m.u[ids], m.v[ids], old[ids]


def design(t, u, v, old, f, ecc=0.0, phase=0.0):
    if ecc:
        p = 1.0 / f[:, None]
        x, y = xy(t[None, :], p, ecc, phase)
        dh, ww = np.polynomial.legendre.leggauss(8)
        for j in np.flatnonzero(old):
            a, b = xy(t[j] + 0.5 * dh, p, ecc, phase)
            x[:, j] = a @ (ww * 0.5)
            y[:, j] = b @ (ww * 0.5)
    else:
        theta = TAU * (f[:, None] * t + phase)
        x, y = np.cos(theta), np.sin(theta)
        x[:, old] *= np.sinc(f[:, None])
        y[:, old] *= np.sinc(f[:, None])
    return np.stack([u * x, u * y, v * x, v * y], axis=-1)


def trials(m, r, n, seed):
    rng = np.random.default_rng(seed)
    # The NACO instrument (shared plate calibration) is sign-flipped as one group.
    # Both positions of each day and both Gaia sources in one week share signs.
    weeks = [f"gaia{int(np.floor(t/7.))}" for t in m.t[: m.ng]]
    images = [x["date"] if x["mode"] == "published" else x["mode"] for x in m.im]
    index = np.unique(weeks + images * 2, return_inverse=True)[1]
    signs = rng.choice([-1.0, 1.0], size=(n, index.max() + 1))
    z = r["z"]
    raw = z.copy()
    raw[m.ng :] = np.linalg.solve(m.W, z[m.ng :])
    raw[: m.ng] *= m.sig
    zsign = m.white((raw * signs[:, index]).T)
    # This is also a direct check that the chosen groups do not split covariance.
    assert np.allclose(zsign.T, signs[:, index] * z)
    return np.column_stack([z, rng.standard_normal((len(z), n)), zsign]), int(index.max() + 1)


def coefficients(row, stat):
    key = "cap_" if stat == "score" else ""
    return np.array([float(row[key + a]) for a in "AFBG"])


def period_grid(t):
    lo, hi = 1.0 / 300.0, 1.0 / 10.0
    return np.linspace(lo, hi, 1 + int(np.ceil(np.ptp(t) * 8.0 * (hi - lo))))


def scan(m, r, freq, n=N, seed=SEED, ecc=0.0, phase=0.0, draws=None):
    res, t, u, v, old = project(m, r)
    z, groups = trials(m, r, n, seed) if draws is None else draws
    rhs0 = res.T @ z
    weight = res.T @ res
    peaks = np.zeros((2, z.shape[1]))
    curve = []
    for k in range(0, len(freq), 48):
        f = freq[k : k + 48]
        x = design(t, u, v, old, f, ecc, phase)
        xt = x.transpose(0, 2, 1)
        normal = (xt @ weight) @ x
        eigen = np.linalg.eigvalsh(normal)
        assert (eigen[:, -1] / eigen[:, 0]).max() < 1.0e8
        tri = np.linalg.cholesky(normal)
        den = np.sqrt(eigen[:, 0] / eigen[:, -1])
        rhs = (xt.reshape(-1, len(t)) @ rhs0).reshape(len(f), 4, -1)
        zsmall = np.linalg.inv(tri) @ rhs
        free = (zsmall * zsmall).sum(axis=1)
        beta = np.linalg.solve(normal, rhs[:, :, 0, None])[:, :, 0]
        aa = np.linalg.norm(beta.reshape(-1, 2, 2), ord=2, axis=(1, 2))
        cap = alpha(1.0 / f, 13.0, HOST, PLX)
        score, coeff, steps = update(
            zsmall,
            tri.transpose(0, 2, 1).copy(),
            cap,
            eigen[:, -1],
            (1.0 - den) / (1.0 + den),
            1.0e-9,
            peaks[1],
        )
        peaks[0] = np.maximum(peaks[0], free.max(axis=0))
        ac = np.linalg.norm(coeff.reshape(-1, 2, 2), ord=2, axis=(1, 2))
        assert np.all(ac <= cap + 1.0e-6)
        assert np.all(score <= free[:, 0] + 1.0e-6)
        for i, nu in enumerate(f):
            curve.append(
                dict(
                    day=1.0 / nu,
                    frequency=nu,
                    ecc=ecc,
                    phase=phase,
                    gain=free[i, 0],
                    score=score[i],
                    axis_mas=aa[i],
                    cap_mas=cap[i],
                    fit_cap_mas=ac[i],
                    batch_max_steps=steps,
                    **dict(zip("AFBG", beta[i])),
                    **{"cap_" + a: q for a, q in zip("AFBG", coeff[i])},
                )
            )
    return curve, peaks, groups


def maxima(m, r, curve, peaks, groups):
    tests = []
    for j, tag in enumerate(["gain", "score"]):
        best = max(curve, key=lambda a: a[tag])
        p = best["day"]
        coef = coefficients(best, tag)
        axis = np.linalg.norm(coef.reshape(2, 2), ord=2)
        w = m.fixed(p, best["ecc"], best["phase"], coef)
        fixed = m.fit(r["theta"], offset=w)
        linear = np.stack([m.fixed(p, best["ecc"], best["phase"], v) for v in np.eye(4)], axis=1)
        refit = m.fit(r["theta"], extra=linear)
        c = refit["beta"][-4:]
        sig = np.linalg.svd(c.reshape(2, 2), compute_uv=False)[0]
        assert fixed["ok"] and refit["ok"]
        for which, null in [("Gaussian", peaks[j, 1 : N + 1]), ("group signs", peaks[j, N + 1 :])]:
            count = int((null >= best[tag]).sum())
            tests.append(
                dict(
                    statistic=tag,
                    noise=which,
                    day=p,
                    ecc=best["ecc"],
                    phase=best["phase"],
                    gain=best[tag],
                    axis_mas=axis,
                    mass_if_dark=calc_mass(p, axis, HOST, PLX),
                    at_cap=bool(j and axis >= best["cap_mas"] - 1.0e-6),
                    groups=groups,
                    nfreq=len(curve),
                    samples=len(null),
                    above=count,
                    p=(1 + count) / (1 + len(null)),
                    p95=np.quantile(null, 0.95),
                    p99=np.quantile(null, 0.99),
                    refit_fixed_gain=r["chi"] - fixed["chi"],
                    refit_free_gain=r["chi"] - refit["chi"],
                    refit_free_mas=sig,
                )
            )
    return tests


def sensitivity(m, r, level):
    # Conditional recovery at the true trial frequency, using the ordinary gain.
    rng = np.random.default_rng(SEED + 1)
    a, b = rng.uniform(0.0, TAU, size=(2, 8192))
    c = rng.uniform(-1.0, 1.0, len(a))
    x, y, s, t = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    dirs = np.column_stack(
        [x * s - y * t * c, -x * t - y * s * c, y * s + x * t * c, -y * t + x * s * c]
    )
    res, *args = project(m, r)
    out = []
    for p in [
        10.0,
        15.0,
        20.0,
        30.0,
        45.0,
        60.0,
        90.0,
        100.0,
        120.0,
        149.6508055,
        180.0,
        240.0,
        300.0,
    ]:
        xx = design(*args, np.array([1.0 / p]))[0]
        g = res @ xx
        unit = np.sum((dirs @ (g.T @ g)) * dirs, axis=1)
        for mass in [0.1, 1.0, 3.0, 5.0, 8.0, 10.0, 13.0]:
            axis = alpha(p, mass, HOST, PLX)
            lam = axis ** 2 * unit
            probability = ncx2.sf(level, 4, lam)
            out.append(
                dict(
                    day=p,
                    mj=mass,
                    axis_mas=axis,
                    host_mj=HOST,
                    plx=PLX,
                    orientations=len(dirs),
                    median_snr=np.median(lam) ** 0.5,
                    threshold=level,
                    mean_power=np.mean(probability),
                    q10=np.quantile(probability, 0.1),
                    q90=np.quantile(probability, 0.9),
                )
            )
    return out


def stress(curve):
    out = []
    for label in [
        "original",
        "joint",
        "no ERIS",
        "no Gaia B",
        "all unblended",
        "remove transit",
        "q=0.53 and B drift",
        "image errors doubled",
    ]:
        m, r = setup(label)
        for stat in ("gain", "score"):
            x = max(curve, key=lambda a: a[stat])
            c = coefficients(x, stat)
            w = m.fixed(x["day"], x["ecc"], x["phase"], c)
            fit = m.fit(r["theta"], offset=w)
            opt = m.fit(r["theta"], extra=w[:, None])
            out.append(
                dict(
                    variant=label,
                    statistic=stat,
                    day=x["day"],
                    gain_fixed=r["chi"] - fit["chi"],
                    gain_scale=r["chi"] - opt["chi"],
                    scale=opt["beta"][-1],
                    converged=bool(fit["ok"] and opt["ok"]),
                )
            )
    return out


def main():
    m, r = setup(NAME)
    freq = period_grid(m.t)
    print("Scanning", len(freq), "periods and", 2 * N, "null trials", flush=True)
    curve, peaks, groups = scan(m, r, freq)
    tests = maxima(m, r, curve, peaks, groups)
    for x in tests:
        print(x, flush=True)
    save("results/scr_periods.csv", curve)
    save("results/scr_peaks.csv", tests)
    save(
        "results/scr_null.csv",
        [
            dict(
                draw=j + 1,
                normal_gain=peaks[0, j + 1],
                normal_score=peaks[1, j + 1],
                grouped_gain=peaks[0, N + j + 1],
                grouped_score=peaks[1, N + j + 1],
            )
            for j in range(N)
        ],
    )
    save("results/scr_power.csv", sensitivity(m, r, tests[0]["p99"]))
    save("results/scr_peak_tests.csv", stress(curve))


if __name__ == "__main__":
    main()
