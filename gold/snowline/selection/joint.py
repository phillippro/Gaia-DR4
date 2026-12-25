"""Predict withheld stars using joint distributions of fitted P, mass and e.

This is a predictive stress test. A near-twin contribution is specified as a
fraction of detected systems in each stratum. The external contamination screens
are unavailable, so no fraction estimated here is a calibrated impurity rate.
"""
import argparse
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.special import xlogy

from audit import OUTPUT, observed, write, require
from model import (
    Response,
    grid,
    LAW,
    NAMES,
    NULLS,
    selected,
    attach_strata,
    NULL_LAWS,
    draw_surveys,
)
from power import divide, limits, quantile95

EDGE = np.array([700.0, 1000.0, 1200.0, 1400.0, 1650.0, 2000.0])
NBIN = 4 * (1 + len(EDGE))
FRACTIONS = (0.0, 0.1, 0.3, 0.5)
PRIORS = ("standard", "knee", "ecc", "joint")
N = 6
OUTCOMES = (*NAMES, "static", "moving", "any")


def codes(x):
    p = np.searchsorted(EDGE, x.period_days, side="right")
    return 4 * p + 2 * (x.fit_mj.to_numpy() >= 10) + (x.eccentricity.to_numpy() >= 0.4)


def counts(obs):
    c = obs.stratum.to_numpy() * NBIN + codes(obs)
    return np.bincount(c, minlength=N * NBIN).reshape(N, NBIN)


def catalogue():
    o = observed().rename(columns={"days": "period_days", "mass_mj": "fit_mj", "e": "eccentricity"})
    return attach_strata(o, "target", True)


class Joint(Response):
    def __init__(self, d, prior="standard"):
        super().__init__(d, N, prior)
        self.nbins = NBIN
        self.bins = codes(d)
        self.code = self.group * NBIN + self.bins


def smooth(resp, law, half=0.5):
    p = resp.prob(law)
    z = resp.effective(law)[:, None]
    return (p * z + half) / (z + NBIN * half)


def mixture(x, twin, f):
    return (1.0 - f) * x + f * twin


def masks(meta):
    fam = meta.family.to_numpy()
    use = {label: np.flatnonzero(fam == label) for label in NAMES}
    fixed = np.isin(fam, NULLS)
    use["static"] = np.flatnonzero(fixed)
    use["moving"] = np.flatnonzero(~fixed)
    use["any"] = np.arange(len(meta))
    return use


class Bank:
    def __init__(self, signals, twins, priors=PRIORS, fractions=FRACTIONS, half=0.5):
        self.twin = smooth(Joint(twins), LAW["flat"], half).ravel()
        labels = []
        arrays = []
        for prior in priors:
            m, p = grid(Joint(signals, prior), half)
            for f in fractions:
                q = mixture(p, self.twin, f)
                require(
                    np.all(q > 0) and np.allclose(q.reshape(-1, N, NBIN).sum(axis=2), 1.0),
                    "Mixture probabilities do not sum to one",
                )
                arrays.append(np.log(q))
                labels.append(m.assign(prior=prior, twin_fraction=f))
        self.logp = np.vstack(arrays)
        self.meta = pd.concat(labels, ignore_index=True)
        self.idx = masks(self.meta)

    def subset(self, allow):
        keep = self.meta.twin_fraction.to_numpy() <= allow + 1.0e-8
        return {name: j[keep[j]] for name, j in self.idx.items()}

    def best(self, y, allow):
        scores = self.logp @ y.ravel()
        return {name: idx[np.argmax(scores[idx])] for name, idx in self.subset(allow).items()}

    def details(self, y, allow):
        scores = self.logp @ y.ravel()
        top = self.best(y, allow)
        sat = np.sum(xlogy(y, y / y.sum(axis=1, keepdims=True)))
        entries = []
        for name, i in top.items():
            rec = self.meta.iloc[i].to_dict()
            entries.append(
                dict(
                    max_twin=allow,
                    comparison=name,
                    log_likelihood=scores[i],
                    delta=2 * (scores[top["any"]] - scores[i]),
                    deviance=2 * (sat - scores[i]),
                    **rec,
                )
            )
        return entries


def held_out(bank, obs, axis):
    """Search only the visible catalogue in each fold. Predict genuinely unseen outcomes."""
    if axis == "mass":
        code = obs.stratum.to_numpy() // 2
    elif axis == "sky":
        code = obs.donor_id.to_numpy(dtype=np.int64) >> 59
    elif axis == "half":
        code = obs.half.to_numpy()
    else:
        raise ValueError(axis)
    require(len(np.unique(code)) == {"mass": 3, "sky": 12, "half": 2}[axis], "Incomplete holdout")
    rows = []
    diagnostics = []
    for f in np.unique(code):
        train = obs.iloc[code != f]
        test = obs.iloc[code == f]
        if axis != "mass":
            require(not train.donor_id.isin(test.donor_id).any(), "Donor leakage")
        y = counts(train)
        q = counts(test)
        require(np.array_equal(y + q, counts(obs)), "Incomplete split")
        for cap in (0.0, 0.5):
            best = bank.best(y, cap)
            forecast = {name: bank.logp[i] @ q.ravel() for name, i in best.items()}
            for name, i in best.items():
                rec = bank.meta.iloc[i].to_dict()
                rows.append(
                    dict(
                        axis=axis,
                        fold=f,
                        max_twin=cap,
                        comparison=name,
                        test_size=len(test),
                        test_logp=forecast[name],
                        vs_period=forecast[name] - forecast["period"],
                        vs_static=forecast[name] - forecast["static"],
                        vs_smooth=forecast[name] - forecast["smooth"],
                        **rec,
                    )
                )
            # Save each held-out prediction for the pre-specified linear contrast.
            j = test.stratum.to_numpy() * NBIN + codes(test)
            for key in ("static", "period", "linear", "moving"):
                lp = bank.logp[best[key], j]
                require(np.isclose(lp.sum(), forecast[key]), "Wrong held-out columns")
                diagnostics.extend(
                    dict(axis=axis, fold=f, max_twin=cap, comparison=key, source_id=int(i), logp=v)
                    for i, v in zip(test.source_id, lp)
                )
    return rows, diagnostics


def predict(d, z, obs, out):
    bank = Bank(d, z)
    fit = []
    folds = []
    pred = []
    for cap in FRACTIONS:
        fit.extend(bank.details(counts(obs), cap))
    for axis in ("mass", "sky", "half"):
        a, b = held_out(bank, obs, axis)
        folds.extend(a)
        pred.extend(b)
    write(fit, "joint_fit", out)
    write(folds, "joint_holdouts", out)
    write(pred, "joint_predictions", out)
    folds = pd.DataFrame(folds)
    summary = []
    for (axis, cap, name), s in folds.groupby(["axis", "max_twin", "comparison"]):
        n = int(s.test_size.sum())
        require(n == len(obs), "Missing forecasts")
        row = dict(
            axis=axis,
            max_twin=cap,
            comparison=name,
            folds=len(s),
            n=n,
            mean_test_logp=s.test_logp.sum() / n,
        )
        for key in ("period", "static", "smooth"):
            delta = s["vs_" + key]
            values = np.array(
                [(delta.sum() - v) / (n - size) for v, size in zip(delta, s.test_size)]
            )
            row.update(
                {
                    f"delta_{key}": delta.sum() / n,
                    f"wins_{key}": int((delta > 1.0e-9).sum()),
                    f"omit_min_{key}": values.min(),
                    f"omit_max_{key}": values.max(),
                }
            )
        summary.append(row)
    write(summary, "joint_summary", out)
    print("Joint models", len(bank.meta), "stars", len(obs), flush=True)
    print(
        pd.DataFrame(summary)
        .query("comparison=='linear'")[
            ["axis", "max_twin", "delta_period", "wins_period", "delta_static", "wins_static"]
        ]
        .to_string(index=False),
        flush=True,
    )


# Simulation cases control the fraction among selected systems, before unseen
# contamination screens. The full likelihood always profiles over all nuisance laws.
MIX_CASES = (("standard", 0.0), ("standard", 0.3), ("knee", 0.1), ("joint", 0.3))
SELECTED_LAWS = ("linear_x2", "linear_x5", "linear_peak_only", "quadratic_x5")
TEST_KEYS = ("linear", "moving")


def scores(bank, y):
    """Two likelihood contrasts. Family order follows grid(), repeated for each prior."""
    y = np.atleast_2d(y)
    # Tile by survey. Results for a family are pooled over all nuisance parameters.
    n = len(y)
    scores = np.empty((n, len(NAMES)))
    if not hasattr(bank, "by_family"):
        order = np.argsort(
            bank.meta.family.map({k: i for i, k in enumerate(NAMES)}).to_numpy(), kind="stable"
        )
        bank.by_family = bank.logp[order]
        bank.starts = np.cumsum([0] + [len(bank.idx[k]) for k in NAMES])[:-1]
        bank.twin_winner = bank.meta.twin_fraction.to_numpy()[order]
        require(
            np.array_equal(bank.meta.family.to_numpy()[order[bank.starts]], NAMES),
            "Wrong family order",
        )
    winners = np.empty(n)
    for start in range(0, n, 64):
        sl = slice(start, start + 64)
        lp = y[sl] @ bank.by_family.T
        scores[sl] = np.maximum.reduceat(lp, bank.starts, axis=1)
        winners[sl] = bank.twin_winner[np.argmax(lp, axis=1)]
    null = scores[:, : len(NULLS)].max(axis=1)
    best = scores.argmax(axis=1)
    return dict(
        linear=np.maximum(0.0, 2 * (scores[:, NAMES.index("linear")] - null)),
        moving=np.maximum(0.0, 2 * (scores.max(axis=1) - null)),
        twin_winner=winners,
        best=best,
    )


def test_law(pop, g, law, prior, frac):
    from power import relabel

    return mixture(pop.prob(relabel(law, prior)), g, frac)


def calibrate(d, z, obs, rep, out):
    parts = divide(d, "block")
    twin_parts = divide(z, "block")
    bank = Bank(parts[0], twin_parts[0])
    totals = counts(obs).sum(1)
    measured = scores(bank, counts(obs).ravel())
    cut = {k: 0.0 for k in TEST_KEYS}
    cv, perf = [], []
    stamp = time.monotonic()
    for j, sample in enumerate(("calibrate", "validate"), 1):
        pop = Joint(parts[j])
        twin = Joint(twin_parts[j]).prob(LAW["flat"])
        laws = list(NULL_LAWS)
        if j == 2:
            laws.extend(LAW[x] for x in SELECTED_LAWS)
        for m, (prior, frac) in enumerate(MIX_CASES):
            for i, law in enumerate(laws):
                p = test_law(pop, twin, law, prior, frac)
                y = draw_surveys(np.random.default_rng([2612231408, j, m, i]), p, totals, rep)
                yhat = scores(bank, y)
                item = dict(prior=prior, fraction=frac, truth=law.name, replicates=rep)
                if sample == "calibrate":
                    for k in TEST_KEYS:
                        q = quantile95(yhat[k])
                        cut[k] = max(cut[k], q)
                        cv.append(dict(test=k, p95=q, **item))
                else:
                    for k in TEST_KEYS:
                        f = np.mean(yhat[k] > cut[k])
                        lo, hi = limits(f, rep)
                        item.update(
                            {
                                k + "_rate": f,
                                k + "_lo": lo,
                                k + "_hi": hi,
                                k + "_cut": cut[k],
                                k + "_observed": measured[k][0],
                            }
                        )
                    item["correct_slope"] = np.mean(yhat["best"] == NAMES.index(law.family))
                    item["twin_winner_mean"] = yhat["twin_winner"].mean()
                    perf.append(item)
            print(
                "Joint",
                sample,
                prior,
                frac,
                len(laws),
                "laws in",
                round(time.monotonic() - stamp, 1),
                "s",
                flush=True,
            )
    for row in cv:
        row["critical"] = cut[row["test"]]
    write(cv, "joint_critical", out)
    write(perf, "joint_power", out)
    print("Joint cut", cut, "observed linear", measured["linear"][0], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    parser.add_argument("--rep", type=int, default=1024)
    parser.add_argument("--only", choices=["predict", "calibrate", "both"], default="both")
    opt = parser.parse_args()
    obs = catalogue()
    d = selected("target", split=True)
    z = selected("twins", split=True)
    if opt.only != "calibrate":
        predict(d, z, obs, opt.out)
    if opt.only != "predict":
        require(opt.rep >= 100, "Use at least 100 simulated surveys per condition")
        calibrate(d, z, obs, opt.rep, opt.out)
