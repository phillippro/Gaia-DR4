"""Replay ../combined-followup/wide.py on archive dates and add UVES.
Reuse the same Sobol points, Gaia compression and model conventions, and
calculate the original Keck-only statistic as a numerical regression test.
"""
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.special import logsumexp
from scipy.stats import qmc

from orbits import MJ, TAU
from rv1510 import rv_chi

DATA, OUT = Path("input"), Path("results")
AU = 149597870700.0
RV = pd.read_csv(OUT / "rv1510.csv", dtype={"source_id": str})
assert RV.source_id.tolist() == ["6212595980924278144"] * 4


def pair():
    d = np.load(DATA / "keck_pair.npz")
    a, b = [SimpleNamespace(**{k[2:]: d[k] for k in d if k[0] == s}) for s in "AB"]
    return a, b, json.loads((DATA / "original_pair.json").read_text())


def solve(H, y):
    Q, R = np.linalg.qr(H, mode="complete")
    p = H.shape[1]
    inv = solve_triangular(R[:p], np.eye(p))
    return inv @ (Q[:, :p].T @ y), inv @ inv.T, Q[:, p:].T


def kepler(t, period, m0, e):
    m = (TAU * t[None, :] / period[:, None] + m0[:, None] + np.pi) % TAU - np.pi
    E = m.copy()
    e = e[:, None]
    for _ in range(7):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    assert np.max(abs(E - e * np.sin(E) - m)) < 1.0e-10
    c = np.cos(E)
    return c - e, np.sqrt(1 - e ** 2) * np.sin(E), 1 - e * c


def sky(angle, x, y, ci, node):
    d = angle[None, :] - node[:, None]
    return x * np.cos(d) + y * ci[:, None] * np.sin(d)


def groups(t, gap):
    idx = np.argsort(t)
    g = np.empty(len(t), int)
    g[idx] = np.r_[0, np.cumsum(np.diff(t[idx]) > gap)]
    return g


class Joint:
    """Eliminate private columns, then marginalize shared terms and both scales.
    The conditional shared-parameter residual for each star is a small Gaussian.
    Compute the norm of their difference under their summed covariance.
    """

    def __init__(self, pair_data, rho=0.0, gap=1.0, order=96, extra=False):
        a, b, r = pair_data
        ha, hb = a.parallax[:, None], b.parallax[:, None]
        k = 1

        def reduce(star, h, rho):
            group = groups(star.day, gap)
            C = (1 - rho) * np.eye(len(group)) + rho * (group[:, None] == group)
            W = np.linalg.inv(np.linalg.cholesky(C))
            X = star.private
            if extra:
                X = np.c_[X, np.sin(3 * star.angle), np.cos(3 * star.angle)]
            X = np.c_[X, h]
            beta, cov, R = solve(W @ X, W @ star.al)
            P = R @ W
            return P @ star.al, P, beta[-k:], cov[-k:, -k:], (cov @ X.T @ W.T @ W)[-k:]

        ra, _, ua, va, _ = reduce(a, ha, 0.0)
        rb, self.P, ub, vb, self.B = reduce(b, hb, rho)
        self.y = rb
        self.diff = ub - ua
        self.dof = len(ra) + len(rb) + k
        x, w = np.polynomial.legendre.leggauss(order)
        ratio = r["reference"]["noise_mas"] / r["target"]["noise_mas"] * np.exp(3 * x)
        V = va * ratio[:, None, None] ** 2 + vb
        self.iv = np.linalg.inv(V).reshape(order, -1)
        self.base = (ra @ ra) / ratio ** 2
        self.logs = np.log(w) - len(ra) * np.log(ratio) - 0.5 * np.linalg.slogdet(V)[1]
        self.zero = self.loglike(np.zeros((1, len(b.day))))[0]
        self.target_zero = rb @ rb
        self.rho = rho

    def loglike(self, s):
        r = self.y - s @ self.P.T
        d = self.diff - s @ self.B.T
        m = (d[:, :, None] * d[:, None, :]).reshape(len(s), -1)
        rss = self.base[None, :] + (r * r).sum(1)[:, None] + m @ self.iv.T
        return logsumexp(self.logs - 0.5 * self.dof * np.log(rss), axis=1)

    def logratio(self, s):
        return self.loglike(s) - self.zero


# Intervals bracket features selected earlier. Recombine by log-width for the global prior.
WINDOWS = [
    (1.0, 78.0),
    (78.0, 86.0),
    (86.0, 104.0),
    (104.0, 116.0),
    (116.0, 150.0),
    (150.0, 175.0),
    (175.0, 300.0),
]
LABEL = ["rest1", "82", "rest2", "110", "rest3", "160", "rest4"]
HOST = 41.79
LO, HI = 0.05, 0.30 * HOST


def vel_factor(v, jitter, offset):
    err = np.hypot(RV.sigma_kms.values, jitter)
    err[-1] = np.hypot(err[-1], offset)
    y = RV.rv_kms.values
    return 0.5 * sum(
        np.exp(0.5 * (rv_chi(y, err)[0] - rv_chi(y, err, v * sign)[0])) for sign in (-1.0, 1.0)
    )


def predictions(d, u, window):
    a, b, r = d
    p, m, e, m0, w, ci, node = u.T
    low, high = window
    p = low * (high / low) ** p
    m = LO + m * (HI - LO)
    e, m0, w, ci, node = 0.6 * e, TAU * m0, TAU * w, 2 * ci - 1, TAU * node
    alpha = ((m + HOST) / MJ * (p / 365.25) ** 2) ** (1 / 3) * m / (m + HOST)
    ref = 2457936.875
    t = np.r_[b.jd - ref, RV.bjd_tdb.values - ref, RV.published_label.values[:3] - ref]
    x, y, D = kepler(t, p, m0, e)
    U = np.cos(w[:, None]) * x - np.sin(w[:, None]) * y
    V = np.sin(w[:, None]) * x + np.cos(w[:, None]) * y
    al = sky(b.angle, U[:, :-7], V[:, :-7], ci, node) * (alpha * r["shared_parallax_mas"])[:, None]
    K = TAU * alpha * AU / 86400000 / p * np.sqrt((1 - ci ** 2) / (1 - e ** 2))
    vel = K[:, None] * (U[:, -7:] / D[:, -7:] + (e * np.cos(w))[:, None])
    return al, vel, m, p, K


def integrate(args):
    d = pair()
    kernels = [Joint(d), Joint(d, 0.5, 7), Joint(d, 0.5, 7, extra=True)]
    out = []
    for rep in range(args.reps):
        for i, (label, window) in enumerate(zip(LABEL, WINDOWS)):
            # Dispersion across independent scrambled Sobol estimates measures numerical error.
            n = args.power if label[0] != "r" else args.power - 1
            seed = 441366 + rep * 41 + i
            points = qmc.Sobol(7, scramble=True, seed=seed).random_base2(n)
            vals = []
            for start in range(0, len(points), 2048):
                al, vel, m, p, K = predictions(d, points[start : start + 2048], window)
                vals.append(
                    np.column_stack(
                        [
                            m,
                            p,
                            K,
                            np.ptp(vel[:, :4], axis=1),
                            vel_factor(vel[:, :4], 0, 1.0),
                            vel_factor(vel[:, :4], 1.0, 1.0),
                            vel_factor(vel[:, :4], 0, 0.0),
                            vel_factor(vel[:, :4], 0, np.inf),
                            vel_factor(vel[:, [4, 5, 6, 3]], 0, np.inf),
                            *[g.logratio(al) for g in kernels],
                        ]
                    )
                )
            values = np.vstack(vals)
            mass, p, K, span, rv, rj, strict, keck, old = values[:, :9].T
            for j, model in enumerate(["independent", "group7", "group7_scan"]):
                gaia = np.exp(values[:, 9 + j])
                for prior, iw in [
                    ("uniform", np.ones(len(mass))),
                    ("log", (HI - LO) / np.log(HI / LO) / mass),
                ]:
                    w = gaia * iw
                    out.append(
                        dict(
                            rep=rep,
                            seed=seed,
                            window=label,
                            model=model,
                            prior=prior,
                            n=len(w),
                            weight=np.log(window[1] / window[0]) / np.log(300),
                            G=np.mean(w),
                            GR=np.mean(w * rv),
                            GRJ=np.mean(w * rj),
                            Gcal=np.mean(w * strict),
                            Gkeck=np.mean(w * keck),
                            Goriginal=np.mean(w * old),
                            R=np.mean(iw * rv),
                            heavy_G=np.mean(w * (mass >= 5)),
                            heavy_GR=np.mean(w * rv * (mass >= 5)),
                            quiet=np.mean(w * (span <= 0.8)),
                            G_ess=w.sum() ** 2 / (w @ w),
                            GR_ess=(w @ rv) ** 2 / np.sum((w * rv) ** 2),
                        )
                    )
            print(rep, label, "finished", flush=True)
        pd.DataFrame(out).to_csv(OUT / "wide_repeats.csv", index=False)


def summarize():
    d = pd.read_csv(OUT / "wide_repeats.csv")
    count = ["G", "GR", "GRJ", "R", "heavy_G", "heavy_GR", "quiet", "Gcal", "Gkeck", "Goriginal"]
    k = ["model", "prior", "rep"]
    full = d[count].multiply(d.weight, axis=0).groupby([d[t] for t in k]).sum().reset_index()
    full["window"] = "1-300"
    full = pd.concat([d[~d.window.str.startswith("rest")], full], ignore_index=True)
    rows = []
    for (model, prior, label), g in full.groupby(["model", "prior", "window"]):
        x = g[count].mean()
        r = dict(
            model=model,
            prior=prior,
            window=label,
            **x.to_dict(),
            RV_given_G=x.GR / x.G,
            UV_given_Keck_G=x.GR / x.Gkeck,
            Gkeck_se=g.Gkeck.sem(),
            RV_jitter_given_G=x.GRJ / x.G,
            RV_given_heavy_G=x.heavy_GR / x.heavy_G,
            heavy_fraction_G=x.heavy_G / x.G,
            heavy_fraction_GR=x.heavy_GR / x.GR,
            predicted_quiet_fraction=x.quiet / x.G,
            GR_se=g.GR.sem(),
            G_se=g.G.sem(),
            RV_given_G_se=(g.GR / g.G).sem(),
            min_G_ess=g.G_ess.min(),
            min_GR_ess=g.GR_ess.min()
        )
        rows.append(r)
    df = pd.DataFrame(rows)
    baseline = pd.read_csv(DATA / "original_wide.csv")
    both = df.merge(
        baseline[["model", "prior", "window", "G", "GR"]],
        on=["model", "prior", "window"],
        suffixes=("", "_legacy"),
        validate="one_to_one",
    )
    assert len(both) == 24
    if len(d.rep.unique()) == 6 and max(d.n) == 2 ** 16:
        np.testing.assert_allclose(both.G, both.G_legacy, rtol=1.0e-6)
        np.testing.assert_allclose(both.Goriginal, both.GR_legacy, rtol=1.0e-6)
    both.to_csv(OUT / "wide_models.csv", index=False)
    print(
        df[["model", "prior", "window", "G", "RV_given_G", "GR", "GR_se", "min_GR_ess"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--power", type=int, default=16)
    parser.add_argument("--reps", type=int, default=6)
    args = parser.parse_args()
    integrate(args)
    summarize()
