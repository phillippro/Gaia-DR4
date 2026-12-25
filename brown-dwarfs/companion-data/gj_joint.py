"""Reweight a physical GJ 1048 B orbit by Gaia and independently observed RVs.

These are prior-conditional likelihood comparisons with a dark satellite.
They are not false-alarm probabilities. Epochs for the historical NIRSPEC
points are only published to 0.01 d. Treat HJD as BJD to this precision.
"""
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.stats import qmc

from blake import GJ
from inventory import read, save
from orbits import JD, KM, MJ, TAU, YR, projected, wave
from pair import Projection, absolute
from rv1510 import rv_chi
from whole import kepler


def observed():
    a = pd.read_csv("results/gj_extended.csv")
    return (
        Time(a.date_jd.values, format="jd", scale="tdb").tcb.jd - JD,
        a.rv_kms.values,
        a.sigma_kms.values,
    )


def gaia_peak(sid):
    return next(
        r
        for r in read("input/joint_shapes.csv")
        if r["source_id"] == sid and r["window"] == "short"
    )


def compared(y, sig, t, entry, unit):
    r = entry
    k = float(r["grid_day"])
    e = float(r["ecc"])
    ph = float(r["phase"])
    coeff = np.array([float(r[a]) for a in "AFBG"])
    vel, K = projected(coeff, t, k, e, ph, float(r["parallax_mas"]))
    null, g = rv_chi(y, sig)
    cost = lambda v: np.minimum(rv_chi(y, sig, v)[0], rv_chi(y, sig, -v)[0]) - null
    d = cost(vel)
    # Stress-test the unknown number of elapsed revolutions to old data.
    z = np.arange(2048) / 2048.0
    trial, _ = projected(coeff, t[None, :], k, e, z[:, None], float(r["parallax_mas"]))
    trial = cost(trial)
    a = dict(
        dataset=unit,
        source_id=r["source_id"],
        period_d=k,
        phase=ph,
        e=e,
        axis_mas=r["axis_mas"],
        K_kms=K,
        measured_span=np.ptp(y[np.isfinite(sig)]),
        predicted_span=np.ptp(vel[np.isfinite(sig)]),
        n=np.isfinite(sig).sum(),
        chi_const=null,
        fixed_cost=d,
        phase_min=trial.min(),
        phase_med=np.median(trial),
        fraction_cost_lt4=np.mean(trial < 4),
        relative_factor=np.exp(-trial * 0.5).mean(),
    )
    return a


def test_templates():
    rows = []
    t, y, err = observed()
    for offset in (np.inf, 1.0):
        for jit in (0.0, 0.25, 0.50, 1.0):
            s = np.hypot(err, jit)
            s[-1] = np.hypot(s[-1], offset)
            rows.append(
                dict(
                    **compared(
                        y,
                        s,
                        t,
                        gaia_peak(GJ),
                        "Blake only" if not np.isfinite(offset) else "Blake + provisional UVES",
                    ),
                    noise_kms=jit
                )
            )
    q = [
        r for r in read("results/cr_series.csv") if r["system"] == "sips" and r["variant"] == "main"
    ]
    if len(q) == 5:
        take = lambda k: np.array([float(r[k]) for r in q])
        t = Time(take("bjd_tdb"), format="jd", scale="tdb").tcb.jd - JD
        y = take("relative_kms")
        for sid in ["6450595924277607040", "6450595924275742848"]:
            for floor in (0.5, 1.0, 2.0):
                s = np.hypot(take("order_se"), floor)
                rows.append(
                    dict(
                        **compared(
                            y,
                            s,
                            t,
                            gaia_peak(sid),
                            "SIPS, only if entire spectrum belongs to this source",
                        ),
                        noise_kms=floor
                    )
                )
    save("results/projected_checks.csv", rows)


class Kernel:
    def __init__(self, data, rho):
        d, x, idx = data
        n = len(d)
        t = d.day.to_numpy()
        order = np.argsort(t)
        cl = np.r_[0, np.cumsum(np.diff(t[order]) > 7.0)][np.argsort(order)]
        # Correlate nearby visits of the same component. Distinct components
        # share a parallax but retain independent velocity and noise terms.
        same = d.source_id.values[:, None] == d.source_id.values
        q = (1.0 - rho) * np.eye(n) + rho * ((cl[:, None] == cl) & same)
        inv = np.linalg.inv(np.linalg.cholesky(q)) / d.sigma.values
        A = np.linalg.qr(inv @ x)[0]
        L = inv - A @ (A.T @ inv)
        Q = L[:, idx]
        self.quad = Q.T @ Q
        self.linear = Q.T @ (L @ d.y.values)

    def value(self, al):
        return al @ self.linear - 0.5 * np.sum(al * (al @ self.quad), axis=1)


def simulate(pts, time, plx, host):
    p, m, e, m0, omega, ci, node = pts.T
    p = 300.0 ** p
    m = 0.05 + 12.95 * m
    e = 0.60 * e
    ci = ci[:, None] * 2.0 - 1
    node = node[:, None] * TAU
    omega = omega[:, None] * TAU
    x, y, D = kepler(time, p, m0 * TAU, e)
    alpha = ((host + m) / MJ * (p / YR) ** 2) ** (1.0 / 3.0) * m / (host + m)
    U = x * np.cos(omega) - y * np.sin(omega)
    V = x * np.sin(omega) + y * np.cos(omega)
    east = U * np.sin(node) + V * np.cos(node) * ci
    north = U * np.cos(node) - V * np.sin(node) * ci
    speed = TAU * KM * alpha / (p * np.sqrt(1.0 - e ** 2))
    vel = speed[:, None] * np.sqrt(1.0 - ci ** 2) * (U / D + e[:, None] * np.cos(omega))
    return m, p, east * (alpha * plx)[:, None], north * (alpha * plx)[:, None], vel


def integrate(reps=6, power=16):
    test_templates()
    data = absolute(GJ)
    prior = gaia_peak(GJ)
    proj = Projection(*data)
    kernels = [Kernel(data, rho) for rho in (0.0, 0.50)]
    p, e, ph = [float(prior[k]) for k in ["grid_day", "ecc", "phase"]]
    coef = np.array([float(prior[a]) for a in "AFBG"])
    gain = float(prior["gain"])
    assert abs(proj.fixed(p, e, ph, coef) - gain) < 1.0e-5
    trial = wave(proj.d, p, e, ph) @ coef
    assert abs(2.0 * kernels[0].value(trial[None, :])[0] - gain) < 1.0e-5
    t, y, err = observed()
    n = len(proj.t)
    time = np.r_[proj.t, t]
    plx = float(prior["parallax_mas"])
    assert len(t) == 7
    records = []
    for i in range(reps):
        seed = 62070 + i
        pts = qmc.Sobol(7, scramble=True, seed=seed).random_base2(power)
        for host in (65.0, 50.0, 82.0):
            blocks = []
            for j in range(0, len(pts), 2048):
                m, period, east, north, v = simulate(pts[j : j + 2048], time, plx, host)
                al = east[:, :n] * proj.u + north[:, :n] * proj.v
                vr = v[:, n:]
                cols = [m, period]
                for model in kernels:
                    cols.append(np.exp(model.value(al)))
                for jit, off in [(0.0, np.inf), (0.5, np.inf), (0.0, 1.0), (0.5, 1.0)]:
                    s = np.hypot(err, jit)
                    s[-1] = np.hypot(s[-1], off)
                    chi = rv_chi(y, s)[0]
                    fac = 0.5 * sum(
                        np.exp(0.5 * (chi - rv_chi(y, s, sign * vr)[0])) for sign in (-1.0, 1.0)
                    )
                    cols.append(fac)
                blocks.append(np.column_stack(cols))
            tab = np.vstack(blocks)
            m = tab[:, 0]
            for prior_name, w in [
                ("flat", np.ones_like(m)),
                ("log", 12.95 / (np.log(13.0 / 0.05) * m)),
            ]:
                for ic, kind in enumerate(["independent", "group7"]):
                    g = w * tab[:, 2 + ic]
                    for col, description in enumerate(
                        ["Keck", "Keck + 0.5", "Keck + UVES", "Keck + UVES + 0.5"]
                    ):
                        h = tab[:, 4 + col]
                        joint = g * h
                        records.append(
                            dict(
                                host_mj=host,
                                model=kind,
                                prior=prior_name,
                                rv=description,
                                rep=i,
                                seed=seed,
                                n=len(w),
                                G=g.mean(),
                                R=(w * h).mean(),
                                GR=joint.mean(),
                                heavy_G=(g * (m >= 5.0)).mean(),
                                heavy_GR=(joint * (m >= 5.0)).mean(),
                                ess=joint.sum() ** 2 / (joint @ joint),
                            )
                        )
        print("GJ1048", i, flush=True)
    save("results/gj_repeats.csv", records)
    out = []
    for key, d in pd.DataFrame(records).groupby(["host_mj", "model", "prior", "rv"]):
        name = dict(zip(["host_mj", "model", "prior", "rv"], key))
        x = d[["G", "R", "GR"]].mean()
        out.append(
            dict(
                **name,
                reps=len(d),
                n=d.n.sum(),
                **x.to_dict(),
                GR_se=d.GR.std() / np.sqrt(len(d)),
                G_se=d.G.std() / np.sqrt(len(d)),
                rv_factor=x.GR / x.G,
                heavy_fraction_G=d.heavy_G.mean() / x.G,
                heavy_fraction_GR=d.heavy_GR.mean() / x.GR,
                min_ess=d.ess.min()
            )
        )
    save("results/gj_models.csv", out)


if __name__ == "__main__":
    integrate()
