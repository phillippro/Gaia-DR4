"""Apparent peak exponent measured on synthetic detections with known input laws."""
from pathlib import Path
import argparse

import numpy as np
from functools import lru_cache
from scipy.optimize import minimize

from audit import OUTPUT, observed, log_radius, require, write
from model import LAW, Response, selected, observed_counts
from peaks import DESIGNS, PRIMARY
from power import EXPERIMENTS
from scaling import WIDTH, align, point

TESTS = (
    "flat",
    "period_1400_x2",
    "radius_x2",
    "linear_x2",
    "linear_x5",
    "linear_peak_only",
    "quadratic_x5",
    "flat_joint",
    "linear_x2_joint",
)


def fit(x, y, w):
    w = w / w.sum()

    def f(v):
        r = y - x * v[0] - v[1]
        wt = w * np.exp(-0.5 * (r / WIDTH) ** 2)
        gr = wt * r / WIDTH ** 2
        return -wt.sum(), -np.array([np.sum(x * gr), gr.sum()])

    fits = []
    for a in (-0.4, 1.0 / 3, 1.0, 2.0):
        p = minimize(
            f,
            [a, np.sum(w * (y - a * x))],
            method="L-BFGS-B",
            jac=True,
            bounds=[(-2.0, 3.0), (-1.0, 1.5)],
            options=dict(ftol=1.0e-14, gtol=1.0e-10),
        )
        require(np.isfinite(p.fun), "Invalid drift fit")
        fits.append(p)
    ans = min(fits, key=lambda z: z.fun)
    return ans.x, -ans.fun


def estimate(d, sizes, law, rep, seed):
    s = Response(d, len(sizes))
    x = np.log10(s.host)
    y = log_radius(s.fitted, s.host, d.fit_mj.to_numpy()) + np.log10(2.7)
    w = s.weight(law)
    weighted = w * sizes[s.group] / np.bincount(s.group, w)[s.group]
    ab, peak = fit(x, y, weighted)
    out = dict(alpha=ab[0], centre_au=10 ** ab[1], score=peak, replicates=rep)
    if not rep:
        return out
    rng = np.random.default_rng(seed)
    cases = []
    for g, n in enumerate(sizes):
        j = np.flatnonzero(s.group == g)
        cases.append(rng.choice(j, size=(rep, n), p=w[j] / w[j].sum()))
    a = np.hstack(cases)
    v = []
    for start in range(0, len(a), 128):
        draws = a[start : start + 128]
        v.append(align(x[draws], y[draws], np.ones_like(draws, dtype=float), ab))
    z = np.vstack(v)
    for i in np.flatnonzero(z[:, 2] > 1.0e-5):
        z[i, :2] = fit(x[a[i]], y[a[i]], np.ones(a.shape[1]))[0]
    require(np.isfinite(z).all(), "Invalid survey drift")
    out["lo"], out["median"], out["hi"] = np.quantile(z[:, 0], [0.025, 0.5, 0.975])
    out["p_le_observed"] = np.mean(z[:, 0] <= observed_alpha())
    out["fallbacks"] = int((z[:, 2] > 1.0e-5).sum())
    return out


@lru_cache(maxsize=1)
def observed_alpha():
    return point(observed())[0][0]


def run(tags, dest, rep):
    rows = []
    for tag in tags:
        if tag == "twins":
            profile, noise, cut, split = "twins", "synthetic", "zero", False
            laws = ["flat"]
        else:
            profile, noise, cut, split, _, _ = EXPERIMENTS[tag]
            laws = TESTS
        d = selected(profile, noise, cut, split)
        sizes = observed_counts(split).sum(1)
        for j, truth in enumerate(laws):
            r = estimate(d, sizes, LAW[truth], rep if tag == PRIMARY else 0, [61031, j])
            rows.append(dict(experiment=tag, truth=truth, **r))
        print(
            tag,
            "exponents",
            [(z["truth"], round(z["alpha"], 3)) for z in rows if z["experiment"] == tag],
            flush=True,
        )
    write(rows, "simulated_drift", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--experiments", nargs="+", default=DESIGNS, choices=DESIGNS)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=2048)
    args = p.parse_args()
    run(args.experiments, args.out, args.rep)
