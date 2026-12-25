"""Blind recovery and false-positive calibration under independent injection responses."""
from pathlib import Path
import argparse
import time

import numpy as np
from scipy.special import xlogy

from audit import OUTPUT, write, require
from model import (
    NBIN,
    NAMES,
    SLOPES,
    NULLS,
    NULL_LAWS,
    SIGNALS,
    STRESS,
    Response,
    Law,
    selected,
    grid,
    observed_counts,
    draw_surveys,
)

NREP = 4096
PRIMARY = "target_matched"
KEYS = ("feature", "linear", "moving")
# "train", "calibrate" and "test" always use disjoint orbit draws. Under sky validation
# the model-training sources and their actual donor cadences are also disjoint.
EXPERIMENTS = {
    PRIMARY: ("target", "synthetic", "zero", True, "block", "standard"),
    "target_sky_a": ("target", "synthetic", "zero", True, "sky0", "standard"),
    "target_sky_b": ("target", "synthetic", "zero", True, "sky1", "standard"),
    "target_pooled": ("target", "synthetic", "zero", False, "block", "standard"),
    "target_knee": ("target", "synthetic", "zero", True, "block", "knee"),
    "target_keep4": ("target", "synthetic", "keep4", True, "block", "standard"),
    "hip_synthetic": ("hip", "synthetic", "zero", False, "block", "standard"),
    "hip_residual": ("hip", "residual", "zero", False, "block", "standard"),
    "field_synthetic": ("field", "synthetic", "zero", False, "block", "standard"),
    "target_residual": ("target", "residual", "zero", True, "block", "standard"),
    "field_residual": ("field", "residual", "zero", False, "block", "standard"),
    "target_bias": ("target", "synthetic", "corrected", True, "block", "standard"),
}


def divide(d, scheme):
    if scheme == "block":
        blocks = np.array_split(np.sort(d.block.unique()), 3)
        require(all(map(len, blocks)), "At least three blocks required")
        folds = [d.loc[d.block.isin(b)] for b in blocks]
    else:
        train = int(scheme[-1])
        rest = d.loc[d.half.ne(train)]
        folds = [d.loc[d.half.eq(train)], rest[rest.block % 2 == 0], rest[rest.block % 2 == 1]]
        for test in folds[1:]:
            for col in ("donor_id", "source_id"):
                require(not folds[0][col].isin(test[col]).any(), "Sky overlap")
    idx = [set(map(tuple, f[["star", "block", "trial"]].to_numpy())) for f in folds]
    require(sum(map(len, idx)) == len(set.union(*idx)) == len(d), "Reused geometry")
    return folds


class Search:
    """Maximize the same fitted-bin log likelihood for observed and mock surveys."""

    def __init__(self, response, half_count=0.5):
        meta, p = grid(response, half_count)
        fam = meta.family.map({k: i for i, k in enumerate(NAMES)}).to_numpy()
        idx = np.argsort(fam, kind="stable")
        self.meta = meta.iloc[idx].reset_index(drop=True)
        self.p = p[idx]
        self.logp = np.log(self.p)
        self.starts = np.r_[0, np.cumsum(np.bincount(fam))]
        self.n = response.n

    def score(self, y):
        y = np.atleast_2d(y)
        n = len(y)
        out = np.empty((n, len(NAMES)))
        winner = np.empty(n, dtype=int)
        # Small matrix tiles also work on a laptop without large temporary copies.
        for j in range(0, n, 256):
            s = slice(j, min(j + 256, n))
            lp = y[s] @ self.logp.T
            out[s] = np.maximum.reduceat(lp, self.starts[:-1], axis=1)
            winner[s] = np.argmax(lp, axis=1)
        best = out.max(axis=1)
        static = out[:, : len(NULLS)].max(axis=1)
        linear = out[:, NAMES.index("linear")]
        b = y.reshape(n, self.n, NBIN)
        sat = xlogy(b, b / b.sum(axis=2, keepdims=True)).sum(axis=(1, 2))
        row = dict(
            feature=np.maximum(0, 2 * (best - out[:, 0])),
            linear=np.maximum(0, 2 * (linear - static)),
            moving=np.maximum(0, 2 * (best - static)),
            deviance=2 * (sat - best),
            lin_minus_period=2 * (np.maximum(linear, out[:, 0]) - np.maximum(out[:, 1], out[:, 0])),
            best=winner,
            family=np.argmax(out, axis=1),
        )
        return row

    def observed(self, y):
        fit = self.score(y.reshape(1, -1))
        ix = fit["best"][0]
        family, centre, width, strength, trend = self.meta.iloc[ix]
        model = Law("best", family, centre, width, strength, trend)
        lp = self.logp @ y.ravel()
        rows = []
        for j, name in enumerate(NAMES):
            i = self.starts[j] + np.argmax(lp[self.starts[j] : self.starts[j + 1]])
            rows.append(
                dict(
                    **self.meta.iloc[i].to_dict(),
                    log_likelihood=lp[i],
                    delta_deviance=2 * (lp[ix] - lp[i])
                )
            )
        return fit, model, rows


def quantile95(x):
    k = int(np.ceil(0.95 * (len(x) + 1)))
    return np.partition(x, k - 1)[k - 1]


def limits(rate, n):
    z = 1.95996398454
    d = 1 + z * z / n
    a = (rate + 0.5 * z * z / n) / d
    b = z * np.sqrt(rate * (1 - rate) / n + z * z / (4 * n * n)) / d
    return max(0.0, a - b), min(1.0, a + b)


def relabel(law, prior):
    if prior == "standard" or law.prior != "standard":
        return law
    return Law(law.name, law.family, law.centre, law.width, law.strength, law.trend, prior)


def series(search, response, law, totals, rep, seed):
    rng = np.random.default_rng(seed)
    return search.score(draw_surveys(rng, response.prob(law), totals, rep))


def critical(search, cal, totals, rep, seed, prior):
    cuts = {k: 0.0 for k in KEYS}
    table = []
    for i, x in enumerate(NULL_LAWS):
        law = relabel(x, prior)
        scores = series(search, cal, law, totals, rep, [seed, 1, i])
        for k in KEYS:
            if k == "feature" and x.family != "smooth":
                continue
            c = float(quantile95(scores[k]))
            cuts[k] = max(cuts[k], c)
            table.append(dict(test=k, truth=x.name, p95=c))
    for r in table:
        r["critical"] = cuts[r["test"]]
        r["replicates"] = rep
    return cuts, table


def evaluate(search, test, law, totals, rep, seed, cuts):
    s = series(search, test, law, totals, rep, seed)
    w = s["family"]
    z = dict(
        truth=law.name,
        true_family=law.family,
        prior=law.prior,
        n=int(totals.sum()),
        replicates=rep,
        min_stratum_ess=np.min(test.effective(law)),
        linear_beats_both=np.mean(s["linear"] > 1e-10),
        median_linear_advantage=np.median(s["lin_minus_period"]),
        deviance_median=np.median(s["deviance"]),
        deviance_p95=np.quantile(s["deviance"], 0.95),
    )
    for k in KEYS:
        p = np.mean(s[k] > cuts[k])
        lo, hi = limits(p, rep)
        z[k + "_rate"] = p
        z[k + "_lo"] = lo
        z[k + "_hi"] = hi
    for j, f in enumerate(NAMES):
        z["wins_" + f] = np.mean(w == j)
    alpha = np.array([SLOPES.get(f, np.nan) for f in NAMES])[w]
    z["near_linear_and_significant"] = np.mean(
        (np.abs(alpha - 1.0) <= 1.0 / 3 + 0.00001) & (s["moving"] > cuts["moving"])
    )
    z["exact_linear_and_significant"] = np.mean((alpha == 1.0) & (s["moving"] > cuts["moving"]))
    return z


def run_experiment(tag, d, rep=NREP, scale=1, half_count=0.5):
    _, _, cut, split, scheme, prior = EXPERIMENTS[tag]
    seed = 2612231400 + list(EXPERIMENTS).index(tag) * 103 + scale
    y = observed_counts(split)
    n = len(y)
    sizes = scale * y.sum(1)
    folds = divide(d, scheme)
    meta = [
        dict(
            experiment=tag,
            scale=scale,
            sample=k,
            stars=len(q.star.unique()),
            donors=q.donor_id.nunique(),
            draws=len(q),
            blocks=q.block.nunique(),
            strata=n,
            min_count=q.groupby("stratum").size().min(),
        )
        for k, q in zip(("train", "calibrate", "test"), folds)
    ]
    tr, ca, te = [Response(f, n, prior=prior) for f in folds]
    engine = Search(tr, half_count)
    cuts, critical_values = critical(engine, ca, sizes, rep, seed, prior)
    laws = list(NULL_LAWS) + list(SIGNALS)
    if tag == PRIMARY and scale == 1:
        laws += list(STRESS)
    rows = [
        evaluate(engine, te, relabel(law, prior), sizes, rep, [seed, 2, i], cuts)
        for i, law in enumerate(laws)
    ]
    for q in (critical_values, rows):
        for x in q:
            x.update(experiment=tag, scale=scale)
    models = []
    diag = []
    # A conditional diagnostic for the target response only. Do not fit
    # candidate periods with the field or acceleration-star backgrounds.
    if tag.startswith("target") and cut == "zero" and scale == 1:
        s, best, models = engine.observed(y)
        for x in models:
            x["experiment"] = tag
        dev = s["deviance"][0]
        b = int(s["best"][0])
        best = relabel(best, prior)
        for sample, prob in [
            ("internal", engine.p[b].reshape(n, NBIN)),
            ("validation", te.prob(best)),
        ]:
            rng = np.random.default_rng([seed, 3, 0 if sample == "internal" else 1])
            synthetic = draw_surveys(rng, prob, sizes, rep)
            null = engine.score(synthetic)["deviance"]
            row = dict(
                experiment=tag,
                sample=sample,
                best=best.family,
                centre=best.centre,
                strength=best.strength,
                width=best.width,
                trend=best.trend,
                deviance=dev,
                mc_median=np.median(null),
                mc_p95=np.quantile(null, 0.95),
                exceed=int((null >= dev).sum()),
                replicates=rep,
                tail=(1 + (null >= dev).sum()) / (rep + 1),
            )
            for k in KEYS:
                row[k] = s[k][0]
                row[k + "_cut"] = cuts[k]
            diag.append(row)
    print(
        tag,
        "x",
        scale,
        "models",
        len(engine.p),
        "thresholds",
        np.round(list(cuts.values()), 3),
        "linear rates",
        [
            (r["truth"], round(r["linear_rate"], 3))
            for r in rows
            if r["truth"]
            in ("flat", "period_1400_x2", "linear_x2", "linear_x5", "linear_peak_only")
        ],
        flush=True,
    )
    return dict(
        power=rows,
        critical_values=critical_values,
        model_fit=models,
        adequacy=diag,
        split_sizes=meta,
    )


def run(tags, out, rep, scales):
    start = time.time()
    tables = {}
    for tag in tags:
        profile, noise, cut, split, _, _ = EXPERIMENTS[tag]
        d = selected(profile, noise, cut, split)
        for scale in scales if tag == PRIMARY else (1,):
            result = run_experiment(tag, d, rep, scale)
            for k, rows in result.items():
                tables.setdefault(k, []).extend(rows)
        print("Elapsed seconds", round(time.time() - start, 2), flush=True)
    for name, rows in tables.items():
        if rows:
            write(rows, name, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--experiments", nargs="+", choices=list(EXPERIMENTS), default=list(EXPERIMENTS))
    p.add_argument("--scales", nargs="+", type=int, default=[1, 2, 4])
    p.add_argument("--rep", type=int, default=NREP)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    if args.rep < 100:
        p.error("At least 100 mock surveys are required for the tail diagnostic.")
    run(args.experiments, args.out, args.rep, args.scales)
