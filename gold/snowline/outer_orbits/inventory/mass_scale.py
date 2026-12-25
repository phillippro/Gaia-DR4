"""Analytic propagation of host mass into the two membership tests.

Hold the fitted stellar reflex orbit fixed, including any template for the
wide binary. Marginalize the independently assigned stellar mass exactly
for each draw. Stellar scales inferred from rounded published companion
summaries are sensitivity checks only. They are not stellar measurements.
"""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from five_model import HOST, ADDED, INPUT, OUT
from assess import published
from migrations import TARGETS, RULES
from forecast_rv import get_draws
from posterior import GM_SUN, AU, DAYS, TAU, MJ, axis, write

SCALES = ("reference", "minus10", "plus10", "axis_period", "ratio")


def cuts(p):
    """Critical host masses in solar units at the mass and axis edges."""
    a1 = axis(p.T)
    unit = GM_SUN * (p[:, 0] * 86400.0 / TAU) ** 2 / AU ** 3
    f = a1 ** 3 / unit
    out = {}
    for m in (10, 20):
        m2 = m / MJ
        out[f"m{m}"] = np.sqrt(m2 ** 3 / f) - m2
    for a in (2, 5, 20):
        # a1/a = m2/(m1+m2), and a^3/unit = m1+m2.
        out[f"a{a}"] = a ** 3 / unit * (1.0 - a1 / a)
    return out


def interval(lo, hi, mean, sigma):
    """Probability for a Gaussian truncated at positive stellar mass."""
    a = (np.maximum(lo, 0.0) - mean) / sigma
    b = (hi - mean) / sigma
    # Symmetry preserves small upper-tail probabilities.
    v = np.where(a > 0.0, ndtr(-a) - ndtr(-b), ndtr(b) - ndtr(a))
    return np.maximum(v, 0.0) / ndtr(mean / sigma)


def membership(c, mean, sigma, restrict):
    lower, upper = (0.6, 1.4) if restrict else (0.0, np.inf)
    floor = np.maximum(lower, c["m10"])
    ceil = np.minimum(upper, c["m20"])
    inner = interval(np.maximum(floor, c["a2"]), np.minimum(ceil, c["a5"]), mean, sigma)
    outer = interval(np.maximum(floor, c["a5"]), np.minimum(ceil, c["a20"]), mean, sigma)
    if np.max(inner + outer) > 1.0 + 1.0e-12:
        raise ArithmeticError("Overlapping classes")
    return inner, outer


def scales(hd, r):
    mu = HOST[hd][0]
    kepler = r.au ** 3 * AU ** 3 / (GM_SUN * (r.years * DAYS * 86400.0 / TAU) ** 2) - r.mass / MJ
    ratio = r.mass / (r.q * MJ)
    return dict(reference=mu, minus10=0.9 * mu, plus10=1.1 * mu, axis_period=kepler, ratio=ratio)


def expected(base, stars):
    """Sum all class assignments. Condition mean differences on outer count > 0."""
    n = len(stars)
    state = np.array(list(product(range(3), repeat=n)))
    w = np.ones(len(state))
    e = np.zeros_like(state, dtype=float)
    for j, (ei, i, o) in enumerate(stars):
        weights = np.vstack([np.maximum(0.0, 1.0 - i - o), i, o])
        prob = weights.mean(1)
        total = (weights * ei).mean(1)
        mean = np.divide(total, prob, out=np.zeros(3), where=prob > 0.0)
        w *= prob[state[:, j]]
        e[:, j] = mean[state[:, j]]
    np.testing.assert_allclose(w.sum(), 1.0, atol=1.0e-12, rtol=0.0)
    ni = (state == 1).sum(1) + len(base)
    no = (state == 2).sum(1)
    valid = no > 0
    mi = (base.sum() + (e * (state == 1)).sum(1)) / ni
    mo = (e * (state == 2)).sum(1)[valid] / no[valid]
    if w[valid].sum() == 0.0:
        raise ValueError("No outer population")
    a = np.average(mi[valid], weights=w[valid])
    b = np.average(mo, weights=w[valid])
    return dict(
        mean_i=w @ ni,
        mean_o=w @ no,
        no_outer=w[~valid].sum(),
        mean_inner_e=a,
        mean_outer_e=b,
        mean_diff=a - b,
    )


def summarize(folder, out):
    inner, old = published()
    rows = []
    tests = []
    e = {}
    prob = {}
    for hd in TARGETS:
        tag = "gaps" if hd == 72659 else "joint"
        p = np.vstack(get_draws(folder, tag, hd))
        c = cuts(p)
        e[hd] = p[:, 1]
        for law, mu in scales(hd, old.loc[hd]).items():
            # Retain the reference absolute error in every substitution.
            sigma = HOST[hd][1]
            i, o = prob[hd, law, False] = membership(c, mu, sigma, False)
            ri, ro = prob[hd, law, True] = membership(c, mu, sigma, True)
            rows.append(
                dict(
                    hd=hd,
                    mode=tag,
                    scale=law,
                    host=mu,
                    sigma=sigma,
                    **{k + "_p50": np.median(v) for k, v in c.items()},
                    inner=i.mean(),
                    outer=o.mean(),
                    both_inner=ri.mean(),
                    both_outer=ro.mean(),
                )
            )
    for law in SCALES:
        for rule in RULES:
            stars = []
            for hd in TARGETS:
                if hd in ADDED and rule == "original_only":
                    continue
                if hd in ADDED and rule == "central_host":
                    if not 0.6 <= scales(hd, old.loc[hd])[law] <= 1.4:
                        continue
                restrict = rule == "all_seven_hosts" or (rule == "draw_host" and hd in ADDED)
                stars.append((e[hd], *prob[hd, law, restrict]))
            record = expected(inner.e.to_numpy(), stars)
            tests.append(dict(scale=law, rule=rule, **record))
            print(law, rule, round(record["mean_o"], 3), round(record["mean_diff"], 4), flush=True)
    write(rows, "host_scale", out)
    write(tests, "host_contrast", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    summarize(**vars(p.parse_args()))
