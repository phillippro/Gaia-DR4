"""Phase-coherent physical comparison for Luhman 16 using both hosts.

Integrate a single circular dark satellite in 10--400 days. The two binary
component masses are total subsystem masses from the dynamical solution.
The linearized nuisance projection is identical to the Gaia/HST search.
"""
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import qmc

import luhman
from inventory import read, save
from orbits import KM, MJ, TAU, YR


def rv_basis(prefix, period):
    meta = read(prefix + "lcr_nights.csv")
    epochs = read(prefix + "lcr_times.csv")
    t = np.array([float(r["tcb_from_epoch"]) for r in epochs])
    W = np.equal.outer([a["night"] for a in meta], [r["night"] for r in epochs]).astype(float)
    assert np.all(W.sum(axis=1) == [int(r["exposures"]) for r in meta])
    W /= W.sum(axis=1)[:, None]
    tau = W @ t
    phase = t[None, :] * TAU / period[:, None]
    Z = np.stack((np.cos(phase) @ W.T, np.sin(phase) @ W.T), axis=2)
    models = {}
    for key, floor, slope, col in [
        ("primary", 0.0, False, "residual"),
        ("extra 0.30", 0.3, False, "residual"),
        ("drift", 0.0, True, "residual"),
        ("graph", 0.0, False, "graph_residual"),
    ]:
        y = np.array([float(r[col]) for r in meta])
        sig = np.hypot([float(r["working_kms"]) for r in meta], floor)
        X = np.column_stack([np.ones_like(tau), (tau - tau.mean()) / YR])[:, : 1 + int(slope)]
        H = np.linalg.qr(X / sig[:, None])[0]
        P = (np.eye(len(y)) - H @ H.T) / sig
        models[key] = normal(P @ Z, P @ y)
    return models


def normal(X, y):
    return np.swapaxes(X, 1, 2) @ y, np.swapaxes(X, 1, 2) @ X


def astro(d, h, period):
    ix = d["host"]
    sel = np.where(ix == 2, 2 * h - 1, ix == h)
    phases = d["t"][None, :] * TAU / period[:, None]
    c = np.cos(phases) * sel
    s = np.sin(phases) * sel
    u, v = d["u"], d["v"]
    X = d["P"] @ np.stack([u * c, u * s, v * c, v * s], axis=2)
    return normal(X, d["y"])


def orients(z):
    ci, ang, phase = z.T
    ci = 2.0 * ci - 1.0
    si = np.sqrt(1.0 - ci * ci)
    ct, st = np.cos(phase * TAU), np.sin(phase * TAU)
    cn, sn = np.cos(ang * TAU), np.sin(ang * TAU)
    return (
        np.stack(
            [
                sn * ct + cn * ci * st,
                -sn * st + cn * ci * ct,
                cn * ct - sn * ci * st,
                -cn * st - sn * ci * ct,
            ],
            axis=1,
        ),
        np.stack([si * ct, -si * st], axis=1),
    )


def integrate_coeff(normal, co, scale):
    lin, H = normal
    one = lin @ co.T
    second = H.reshape(len(lin), -1) @ ((co[:, :, None] * co[:, None, :]).reshape(len(co), -1)).T
    return scale[:, None] * one, scale[:, None] ** 2 * second


def marginal(lin, diag, masses, weights):
    # Expectation of joint likelihood ratios replaces separate maximizations
    # over period and inclination. Integrate mass by log-space quadrature.
    rates = np.zeros((lin.shape[0], len(weights)))
    for j in range(0, len(lin), 32):
        sl = slice(j, j + 32)
        ell = (lin[sl, :, None] - 0.5 * diag[sl, :, None] * masses) * masses
        avg = np.mean(np.exp(ell), axis=1)
        rates[sl] = avg @ weights.T
    return rates


def weights(n=48):
    lower = 0.01
    upper = 13.0
    u, w = np.polynomial.legendre.leggauss(n)
    w *= 0.5
    m = lower * (upper / lower) ** ((u + 1.0) / 2.0)
    q = np.stack([w, w * m / (w @ m)])
    return m, q


def summarize(d, prefix, nfreq=2305, reps=6, power=8):
    f = np.linspace(1.0 / 400.0, 1.0 / 10.0, nfreq)
    period = 1.0 / f
    fw = np.r_[0.5, np.ones(nfreq - 2), 0.5] * period
    fw /= fw.sum()
    rv = rv_basis(prefix, period)
    m, q = weights()
    samples = []
    curve = []
    final = []
    for h in [0, 1]:
        data = astro(d, h, period)
        total = d["masses"][h]
        au = ((total / MJ) * (period / YR) ** 2) ** (1 / 3) / total
        records = defaultdict(list)
        for trial in range(reps):
            seed = 66627 + trial
            points = qmc.Sobol(3, scramble=True, seed=seed).random_base2(power)
            coeff, radial = orients(points)
            a, H = integrate_coeff(data, coeff, au * d["parallax"])
            results = {"Gaia+HST": marginal(a, H, m, q)}
            for name, basis in rv.items():
                b, D = integrate_coeff(basis, radial, (1 - 2 * h) * au * TAU * KM / period)
                results[name] = marginal(a + b, H + D, m, q)
            for k, post in results.items():
                for j, prior in enumerate(("log", "uniform")):
                    r = post[:, j]
                    records[k, prior].append(r)
                    samples.append(
                        dict(
                            host="AB"[h], prior=prior, series=k, seed=seed, signal_over_null=fw @ r
                        )
                    )
            print(h, trial, results["primary"].T @ fw, flush=True)
        for (k, prior), sets in records.items():
            totals = np.array(sets) @ fw
            r = np.mean(sets, axis=0)
            for P, ratio in zip(period, r):
                curve.append(
                    dict(host="AB"[h], prior=prior, series=k, period_d=P, orbit_over_null=ratio)
                )
            ind = np.argmax(r)
            odds = fw @ r
            initial = fw @ np.mean(records["Gaia+HST", prior], axis=0)
            coarse = r[::2]
            w = fw[::2]
            final.append(
                dict(
                    host="AB"[h],
                    prior=prior,
                    series=k,
                    orbit_over_null=odds,
                    mc_se=np.std(totals, ddof=1) / np.sqrt(reps),
                    coarse_odds=coarse @ w / w.sum(),
                    rv_given_sky=odds / initial,
                    local_peak=period[ind],
                    local_ratio=r[ind],
                    nfreq=nfreq,
                    orientations=reps * 2 ** power,
                    mass_nodes=len(m),
                    total_mj=total,
                )
            )
    save(prefix + "lcr_evidence.csv", final)
    save(prefix + "lcr_grid.csv", curve)
    save(prefix + "lcr_integrations.csv", samples)


if __name__ == "__main__":
    p, d = luhman.load()
    if "--partial" in sys.argv:
        summarize(d, "scratch/", 1153, 3, 6)
    else:
        summarize(d, "results/")
