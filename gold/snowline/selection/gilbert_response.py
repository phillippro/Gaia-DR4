"""Follow-up using the empirical mass and mass-ratio trends in Gilbert et al. Tables 3 and 4."""
import argparse
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.optimize import brentq

from audit import GROUPS, OUTPUT, require, write, checked
from gilbert import tables
from model import Response, attach_strata
from native import MJ
from orbit_integrals import LOG_P, SUMMARY
from peaks import density
from physical import (
    population_weight,
    integrated,
    likelihood,
    best_indices,
    data_frames,
    comparisons,
    LAWS,
    N_CELL,
)
from velocity_native import posteriors
from volume_joint import integral
from volume_power import trials

LIMIT = 0.9
SCALE = 0.2
CENTRE = 0.53
WIDTH = 0.12
KEYS = (
    "flat_standard",
    "rising_standard",
    "falling_standard",
    "turnover_standard",
    "1400_x2",
    "1400_x5",
    "2p7au_x2",
    "2p7au_x5",
    "nominal_x2",
    "nominal_x5",
)
VARIANTS = ["flat"] + [
    k + "_" + f for k in ("mass", "ratio") for f in ("exp", "mix", "lower", "upper")
]


def exp_mean(k):
    if abs(k) < 1.0e-4:
        return 0.5 + k / 12.0 - k ** 3 / 720.0
    return -1.0 / np.expm1(-k) - 1.0 / k


@lru_cache(maxsize=512)
def exponent(mu):
    return brentq(lambda k: exp_mean(k) - mu / LIMIT, -100.0, 100.0, xtol=1.0e-13)


def terms():
    # Means and normalizations of two densities truncated to the trial support.
    a = LIMIT / SCALE
    b = -CENTRE / WIDTH
    c = (LIMIT - CENTRE) / WIDTH
    norm1 = -np.expm1(-a * a / 2)
    norm2 = ndtr(c) - ndtr(b)
    mean1 = (SCALE * np.sqrt(2 * np.pi) * (ndtr(a) - 0.5) - LIMIT * np.exp(-a * a / 2)) / norm1
    mean2 = CENTRE + WIDTH * (np.exp(-b * b / 2) - np.exp(-c * c / 2)) / (
        np.sqrt(2 * np.pi) * norm2
    )
    return mean1, mean2, norm1, norm2


class Curve:
    def __init__(self, tables, variant):
        self.variant = variant
        if variant == "flat":
            return
        self.axis, self.model = variant.split("_")
        a = tables[self.axis]
        col = {"exp": "mean", "mix": "mean", "lower": "mean_lo75", "upper": "mean_hi75"}[self.model]
        self.edges = a.low.to_numpy()
        self.upper = a.high.iat[-1]
        self.mu = a[col].to_numpy()
        if self.model == "mix":
            u, v, self.nr, self.ng = terms()
            self.f = (self.mu - u) / (v - u)
            require(
                np.all((self.f > 0) & (self.f < 1)),
                "A tabulated mean lies outside the mixture range",
            )
        else:
            k = self.k = np.array([exponent(m) for m in self.mu])
            self.z = np.divide(k, np.expm1(k), out=np.ones_like(k), where=k != 0.0)

    def weight(self, m, h, e):
        """Density relative to uniform in e at the given *true* dark mass and host mass."""
        m, h, e = np.broadcast_arrays(m, h, e)
        require(np.all((e >= 0.0) & (e <= LIMIT + 1.0e-7)), "Extrapolation in eccentricity")
        if self.variant == "flat":
            return np.ones_like(e, dtype=float)
        x = m if self.axis == "mass" else m / (MJ * h)
        j = np.searchsorted(self.edges, x, side="right") - 1
        require(j.min() >= 0 and x.max() < self.upper, "Extrapolation beyond a Gilbert table")
        if self.model == "mix":
            w = self.f[j]
            ray = e * np.exp(-0.5 * (e / SCALE) ** 2) / (SCALE ** 2 * self.nr)
            gauss = np.exp(-0.5 * ((e - CENTRE) / WIDTH) ** 2) / (
                np.sqrt(2 * np.pi) * WIDTH * self.ng
            )
            return LIMIT * ((1.0 - w) * ray + w * gauss)
        return self.z[j] * np.exp(self.k[j] * e / LIMIT)


def basis():
    # The labels index precisely the fixed laws reported by the larger search.
    ix = comparisons()
    laws = [LAWS[ix[k].item()] for k in KEYS]
    require(all(law.prior == "standard" for law in laws), "Duplicate eccentricity modifier")
    return laws


def catalogue(case):
    if case == "survey":
        return trials(), trials(profile="twins")

    def original(profile):
        z = checked(profile)
        a = attach_strata(z.loc[z.injected], "target", True)
        a["stratum"] = 2 * a.stratum + a.half
        a["weight"] = 1.0
        a["control"] = z.loc[~z.injected, "selected"].to_numpy()
        return a

    return original("target"), original("twins")


def periods(case, data, noise, k, laws):
    a, t = (x[x.noise.eq(noise)].reset_index(drop=True) for x in data)

    def divisor(x):
        v = x.groupby("stratum")
        return v.star.nunique().reindex(range(N_CELL)).to_numpy() * x.block.nunique()

    n = divisor(a)
    nt = divisor(t)
    require(n.min() > 0 and nt.min() > 0, "Empty sensitivity cell")
    z = t.loc[t.selected]
    twin = np.bincount(z.stratum, z.area / z.weight, minlength=N_CELL) / (nt * LOG_P)
    bg = np.zeros(N_CELL)
    if case == "survey":
        np.testing.assert_array_equal(nt, n)
        bg = (np.bincount(a.stratum, a.control) + np.bincount(t.stratum, t.control)) / (28.0 * n)
    # Match the period-only diagnostic. It conditions on detected counts per mass group for
    # the survey, and also on the two sensitivity strata for the original target group.
    m = a.selected.to_numpy()
    z = a.loc[m].copy()
    host_weight = z.weight.to_numpy()
    z["area"] = z.area / host_weight
    r = Response(z, N_CELL)
    x, ix = np.unique(r.host, return_inverse=True)
    weights = np.stack([r.weight(law) for law in laws])
    per_host = weights / np.stack([integral(x, law)[ix] for law in laws])
    true = a.true_mj.ge(5.0) & a.true_mj.lt(20.0)
    exposure = []
    for g in GROUPS:
        for b in ("inner", "centre", "outer"):
            j = true & a.group.eq(g) & a.true_band.eq(b)
            idx = np.flatnonzero(j)
            require(len(idx) > 0, "No trials in a measured snow-line band")
            exposure.append((g, b, idx))
    codes = r.group // (4 if case == "survey" else 2)
    sizes = k.reshape((3, -1) if case == "survey" else (6, -1)).sum(1)
    group = [z.group.eq(g).to_numpy() for g in GROUPS]
    return dict(
        a=a,
        z=z,
        host_weight=host_weight,
        m=m,
        n=n,
        twin=twin,
        bg=bg,
        cells=r.group,
        weights=weights,
        base=per_host,
        exposure=exposure,
        codes=codes,
        sizes=sizes,
        groups=group,
    )


def adjust(curve, design, head):
    a, z = design["a"], design["z"]
    w = curve.weight(a.true_mj, a.host_msun, a.true_e)
    sel = a.selected.to_numpy()
    correct = sel & a.err.le(0.05).to_numpy()
    area = w * a.area.to_numpy()
    rec = []
    for g, b, j in design["exposure"]:
        weight = area[j]
        rec.append(
            dict(
                **head,
                group=g,
                band=b,
                trials=len(j),
                effective=weight.sum() ** 2 / (weight @ weight),
                p_selected=np.average(sel[j], weights=weight),
                p_correct=np.average(correct[j], weights=weight)
            )
        )
    # Fixed-mass normalizations stay unchanged as the density integrates to 1 for any mass.
    weight = w[design["m"]]
    rate = np.stack(
        [
            np.bincount(design["cells"], weights=weight * v, minlength=N_CELL) / design["n"]
            for v in design["base"]
        ]
    )
    require(np.all((rate > 0.0) & (rate < 1.0)), "Invalid weighted recovery")
    pred = []
    codes = design["codes"]
    sizes = design["sizes"]
    for j, key in enumerate(KEYS):
        h = weight * design["weights"][j] * design["host_weight"]
        h = h * sizes[codes] / np.bincount(codes, h)[codes]
        np.testing.assert_allclose(np.bincount(codes, h), sizes)
        row = dict(
            **head,
            law=key,
            central=h @ z.fit_band.eq("centre").to_numpy(),
            measured=h.sum(),
            effective=h.sum() ** 2 / (h @ h)
        )
        for g, take in zip(GROUPS, design["groups"]):
            grid, f = density(z.period_days.to_numpy()[take], h[take])
            row[g] = grid[f.argmax()]
        row["ratio"] = row["high"] / row["low"]
        pred.append(row)
    return rec, pred, (rate, design["twin"], design["bg"])


def measurements(case, d, laws, curves):
    sid, h, raw, meta = posteriors(case)
    np.testing.assert_array_equal(sid, d.source_id)
    np.testing.assert_allclose(h, d.host_msun, rtol=1.0e-11)
    k = {key: meta[:, :, j] for j, key in enumerate(SUMMARY)}
    e = raw[:, :, 1, :].astype(float)
    m = raw[:, :, 2, :].astype(float)
    for c in curves:
        w = c.weight(m, h[:, None, None], e)
        a = population_weight(h, raw, laws, eccentricity_weight=w)
        yield c, integrated(k, a), np.max(abs(np.log(a[:, :, 0] / a[:, :, 1])), axis=1)


def folds(case, info, head, d, n, k, rate, gaps):
    score = likelihood(case, info, d.stratum.to_numpy(), n, k, rate, case == "survey")
    rows = []
    for mask in (-1, 0, 1):
        test = np.arange(N_CELL) % 2 == mask
        val, pred, u, f = best_indices(case, score, ~test, False)
        train = np.argmax(val)
        eval_mask = ~test if mask == -1 else test
        sel = pred[eval_mask].sum(0)
        for i, name in enumerate(KEYS):
            rows.append(
                dict(
                    **head,
                    holdout=mask,
                    law=name,
                    best_on_train=KEYS[train],
                    test_n=k[eval_mask].sum(),
                    relative_train=val[i] - val[0],
                    relative_test=sel[i] - sel[0],
                    vs_period_x2=sel[i] - sel[KEYS.index("1400_x2")],
                    vs_period_x5=sel[i] - sel[KEYS.index("1400_x5")],
                    twin=u[i],
                    fraction_low=f[i, 0],
                    fraction_mid=f[i, 1],
                    fraction_high=f[i, 2],
                    max_integration_gap=gaps[i]
                )
            )
    return rows


def run(dest, check_only=False):
    data = tables()
    curves = [Curve(data, v) for v in VARIANTS]
    laws = basis()
    recovery = []
    predicted = []
    log = []
    for case in ("target", "survey"):
        d, n, k = data_frames(case)
        if not check_only:
            a = catalogue(case)
            cells = {noise: periods(case, a, noise, k, laws) for noise in ("synthetic", "residual")}
        for c, integrals, gaps in measurements(case, d, laws, curves):
            name, info = next(integrals)
            require(name == "combined" and np.isfinite(info[0]).all(), "Invalid combined estimates")
            if check_only:
                print(case, c.variant, "largest log discrepancy", np.max(gaps), flush=True)
                continue
            for noise, design in cells.items():
                head = dict(case=case, variant=c.variant, noise=noise)
                rec, pred, rate = adjust(c, design, head)
                recovery += rec
                predicted += pred
                log += folds(case, info, head, d, n, k, rate, gaps)
            print(case, c.variant, "complete", flush=True)
    if not check_only:
        write(recovery, "gilbert_recovery", dest)
        write(predicted, "gilbert_prediction", dest)
        write(log, "gilbert_models", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check-only", action="store_true")
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    run(args.out, args.check_only)
