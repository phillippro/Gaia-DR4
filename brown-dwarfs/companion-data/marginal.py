"""Integrate the RV prediction over local families of astrometric orbits.

These periods were picked after looking at the astrometry. No integrated
quantity here is a discovery statistic or a prior on the number of moons.
"""
import numpy as np
import pandas as pd
from scipy.stats import qmc

from inventory import save
from orbits import KM, TAU, alpha, ecc_anomaly, xy
from pair import projections
from rv1510 import HOST, MASS, PLX, rv_chi

CAP = 0.30 * MASS
WINDOWS = [82.15, 109.59, 160.00]
OFFSETS = [(0.0, 0.0), (0.0, 1.0), (0.0, np.inf), (0.5, 1.0), (1.0, 1.0)]


def geometry(ci, node, omega):
    # east,north,z = Rz(node) Rx(i) Rz(omega) [X,Y,0].
    ca, sa, cb, sb = np.cos(node), np.sin(node), np.cos(omega), np.sin(omega)
    si = np.sqrt(np.maximum(0.0, 1.0 - ci * ci))
    return np.column_stack(
        [
            ca * cb - sa * sb * ci,
            -ca * sb - sa * cb * ci,
            sa * cb + ca * sb * ci,
            -sa * sb + ca * cb * ci,
            si * sb,
            si * cb,
        ]
    )


def velocities(t, p, e, ph, coef, plx=PLX):
    u = ecc_anomaly(t[None, :] / p + ph, e)
    k = TAU * KM / (plx * p)
    z = coef[:, 4:5]
    w = coef[:, 5:]
    v = k * (-z * np.sin(u) + np.sqrt(1 - e * e) * w * np.cos(u)) / (1 - e * np.cos(u))
    return v, (k * np.hypot(z, w) / np.sqrt(1.0 - e * e)).ravel()


def draw(u, p0, span, e_max):
    # Each node is paired with its sky-identical opposite in the RV calculation.
    freq = 1.0 / p0 + (u[:, 0] - 0.5) / span
    period = 1 / freq
    mass = CAP * u[:, 1]
    ci = 2 * u[:, 2] - 1
    node = TAU * u[:, 3]
    phi = u[:, 4]
    e = u[:, 5] * e_max
    omega = TAU * u[:, 6] if e_max > 0 else np.zeros_like(e)
    c = geometry(ci, node, omega) * alpha(period, mass, MASS, PLX)[:, None]
    return period[:, None], e[:, None], phi[:, None], c, mass, ci


def generate(pr, obs, p0, e_max, u):
    primary = pr["pair"]
    index = {
        key: pd.Index(primary.d.transit_id).get_indexer(z.d.transit_id) for key, z in pr.items()
    }
    assert min(min(v) for v in index.values()) >= 0
    t, y, se = obs
    out = []
    for j in range(0, len(u), 2048):
        p, e, ph, c, mass, ci = draw(u[j : j + 2048], p0, np.ptp(primary.t), e_max)
        a, b = xy(primary.t[None, :], p, e, ph)
        sky = (c[:, 0:1] * a + c[:, 1:2] * b) * primary.u + (
            c[:, 2:3] * a + c[:, 3:4] * b
        ) * primary.v
        vel, k = velocities(t, p, e, ph, c)
        block = dict(mass=mass, ci=ci, K=k, span=np.ptp(vel, axis=1), period=p.ravel(), e=e.ravel())
        for key, fit in pr.items():
            block[key] = fit.gain(sky[:, index[key]])
        for i, (jitter, offset) in enumerate(OFFSETS):
            s = np.hypot(se, jitter)
            s[-1] = np.hypot(s[-1], offset)
            zero, g = rv_chi(y, s)
            alt, g = rv_chi(y, s, vel[None, :, :] * np.array([-1.0, 1.0])[:, None, None])
            block["rv" + str(i)] = np.exp((zero - alt) * 0.5).mean(axis=0)
        out.append(block)
    return {k: np.concatenate([part[k] for part in out]) for k in out[0]}


def ess(w):
    return 1 / np.dot(w, w)


def quant(v, w):
    order = np.argsort(v)
    return np.interp([0.05, 0.5, 0.95], np.cumsum(w[order]), v[order])


def weights(mass, prior):
    if prior == "uniform":
        return np.ones_like(mass)
    if prior == "high mass":
        return (mass >= 7.0).astype(float)
    if prior == "log":
        return np.where(mass >= 0.25, 1 / np.maximum(mass, 0.25), 0.0)
    raise ValueError(prior)


def summarize(draws, fit, posterior, prior, reps):
    gain = draws[fit]
    mass = draws["mass"]
    base = weights(mass, prior)
    if posterior == "fixed":
        factor = np.exp(gain * 0.5)
    else:
        factor = np.exp(-0.5 * posterior.df * np.log1p(-gain / posterior.chi))
    ast = base * factor
    pre = ast / ast.sum()
    a = ast.reshape(reps, -1).sum(axis=1)
    baseline = base.reshape(reps, -1).sum(axis=1)
    astrep = a / baseline
    summary = dict(
        series=fit,
        scale="fixed" if posterior == "fixed" else "integrated",
        prior=prior,
        total=len(mass),
        ess_ast=ess(pre),
        ast_local=ast.sum() / base.sum(),
        ast_rep_se=astrep.std(ddof=1) / np.sqrt(reps),
        ast_high_prob=pre @ (mass >= 7.0),
        ast_small_span=pre @ (draws["span"] <= 1.0),
        ast_high_incl=pre @ (np.abs(draws["ci"]) <= 0.5),
    )
    rows = []
    for i, (jitter, offset) in enumerate(OFFSETS):
        raw = ast * draws["rv" + str(i)]
        per_rep = raw.reshape(reps, -1).sum(axis=1) / a
        post = raw / raw.sum()
        row = dict(
            **summary,
            jitter_kms=jitter,
            uv_offset_sd=offset,
            ratio=raw.sum() / ast.sum(),
            ratio_rep_se=per_rep.std(ddof=1) / np.sqrt(reps),
            min_rep=per_rep.min(),
            max_rep=per_rep.max(),
            ess_joint=ess(post),
            joint_high_prob=post @ (mass >= 7.0),
            joint_small_span=post @ (draws["span"] <= 1.0),
            joint_high_incl=post @ (np.abs(draws["ci"]) <= 0.5)
        )
        rows.append(row)
    return rows


def run(power=16, reps=8):
    pr = projections(HOST)
    d = pd.read_csv("results/rv1510.csv")
    obs = d[["tcb_from_2017", "rv_kms", "sigma_kms"]].values.T
    rows = []
    checks = []
    summ = []
    for k, p0 in enumerate(WINDOWS):
        for i, e_max in enumerate([0.0, 0.6]):
            pts = [
                qmc.Sobol(7, scramble=True, seed=854939 + 10000 * k + 100 * i + j).random_base2(
                    power
                )
                for j in range(reps)
            ]
            dr = generate(pr, obs, p0, e_max, np.vstack(pts))
            setup = dict(
                center_day=p0,
                half_width_invday=0.5 / np.ptp(pr["pair"].t),
                e_max=e_max,
                repeats=reps,
                power=power,
            )
            for a, target in pr.items():
                for prior in ["uniform", "log", "high mass"]:
                    for how in ["fixed", target]:
                        if how != "fixed" and (a != "pair" or prior != "uniform"):
                            continue
                        sample = summarize(dr, a, how, prior, reps)
                        rows.extend([dict(**setup, **r) for r in sample])
                if a == "pair":
                    w = np.exp(dr["pair"] * 0.5)
                    for label, r in [
                        ("astrometry", w),
                        ("with RV", w * dr["rv1"]),
                        ("Keck only", w * dr["rv2"]),
                    ]:
                        for var in ["mass", "K", "span", "ci", "period", "e"]:
                            lo, mid, hi = quant(dr[var], r / r.sum())
                            summ.append(
                                dict(
                                    **setup,
                                    series=a,
                                    model=label,
                                    variable=var,
                                    q05=lo,
                                    q50=mid,
                                    q95=hi
                                )
                            )
                    for j in range(reps):
                        sl = slice(2 ** power * j, 2 ** power * (j + 1))
                        r = w[sl]
                        checks.append(
                            dict(
                                **setup,
                                scramble=j,
                                ast_local=r.mean(),
                                ess_ast=ess(r / r.sum()),
                                ratio=(r @ dr["rv1"][sl]) / r.sum()
                            )
                        )
            m = [
                r
                for r in rows
                if r["series"] == "pair"
                and r["prior"] == "uniform"
                and r["scale"] == "fixed"
                and r["center_day"] == p0
                and r["e_max"] == e_max
            ]
            print(
                p0,
                e_max,
                "ess",
                round(m[0]["ess_ast"]),
                "ast_local",
                round(m[0]["ast_local"], 2),
                "RV factors",
                *[round(r["ratio"], 3) for r in m],
                "SE",
                round(m[1]["ratio_rep_se"], 4),
                flush=True
            )
    save("results/rv1510_marginal.csv", rows)
    save("results/rv1510_scrambles.csv", checks)
    save("results/rv1510_quantiles.csv", summ)


if __name__ == "__main__":
    run()
