"""Extra calibration against finite-response fluctuations in the primary search.

Developed after examining the three-block trial. No blocks 4 or 5 are used for
training or threshold choice. We always report the original and the stricter rule.
"""
import argparse
from pathlib import Path
import time

import numpy as np
import pandas as pd

from audit import OUTPUT, write, require
from model import (
    NBIN,
    NULL_LAWS,
    SIGNALS,
    STRESS,
    Response,
    selected,
    observed_counts,
    draw_surveys,
)
from power import Search, divide, quantile95, limits, KEYS

SEED = 2612231401
ARM = ("pooled", "first", "second", "orbit_weights", "schedule_weights")


def multinomial_matrix(rng, prob, totals):
    """Independent multinomials allowing different bin probabilities on each row."""
    n, g, k = prob.shape
    require(
        len(totals) == g and np.min(prob) >= 0 and np.allclose(prob.sum(-1), 1.0),
        "Bad survey probabilities",
    )
    out = np.empty((n, g, k), dtype=np.int64)
    wait = np.flip(np.cumsum(np.flip(prob, axis=2), axis=2), axis=2)
    remaining = np.broadcast_to(totals, (n, g)).copy()
    for j in range(k - 1):
        p = np.divide(
            prob[:, :, j],
            wait[:, :, j],
            out=np.zeros_like(remaining, dtype=float),
            where=wait[:, :, j] > 0,
        )
        val = rng.binomial(remaining, np.clip(p, 0.0, 1.0))
        out[:, :, j] = val
        remaining -= val
    out[:, :, -1] = remaining
    require(np.all(out.sum(axis=2) == totals), "Count changed")
    return out.reshape(n, -1)


def perturbed(d, ref, law, totals, rep, rng, level):
    """Positive exponential multiplier bootstrap on a calibration response.

    A donor weight is shared by all its times, stars, periods and fitted bins.
    An orbit weight affects a single accepted simulation. The two perturbations
    are separate sensitivity checks, never a combined error bar.
    """
    w = ref.weight(law)
    if level == "schedule_weights":
        keys, idx = np.unique(d.donor_id, return_inverse=True)
    elif level == "orbit_weights":
        keys = idx = np.arange(len(d))
    else:
        raise ValueError(level)
    chunks = []
    length = NBIN * ref.n
    for start in range(0, rep, 128):
        num = min(128, rep - start)
        weights = w[None, :] * rng.exponential(size=(num, len(keys)))[:, idx]
        code = ref.code[None, :] + length * np.arange(num)[:, None]
        total = np.bincount(code.ravel(), weights.ravel(), minlength=num * length).reshape(
            num, ref.n, NBIN
        )
        q = total / total.sum(-1, keepdims=True)
        chunks.append(multinomial_matrix(rng, q, totals))
    return np.vstack(chunks)


def calibrate(search, ca, totals, rep):
    blocks = np.unique(ca.block)
    require(np.array_equal(blocks, [2, 3]), "Only calibration blocks 2 and 3 are allowed")
    base = Response(ca, len(totals))
    half = [Response(ca[ca.block.eq(b)], len(totals)) for b in blocks]
    critical = {k: {} for k in KEYS}
    detail = []
    for j, key in enumerate(ARM):
        for i, law in enumerate(NULL_LAWS):
            seed = [SEED, 1, i] if j == 0 else [261223350, j, i]
            rng = np.random.default_rng(seed)
            if j < 3:
                r = base if j == 0 else half[j - 1]
                surveys = draw_surveys(rng, r.prob(law), totals, rep)
            else:
                surveys = perturbed(ca, base, law, totals, rep, rng, key)
            scores = search.score(surveys)
            for k in KEYS:
                if k == "feature" and law.family != "smooth":
                    continue
                val = quantile95(scores[k])
                critical[k][key] = max(critical[k].get(key, 0), val)
                detail.append(
                    dict(calibration=key, test=k, truth=law.name, p95=val, replicates=rep)
                )
        print("Calibration", key, "linear threshold", round(critical["linear"][key], 3), flush=True)
    for x in detail:
        c = critical[x["test"]]
        x.update(arm_max=c[x["calibration"]], original=c["pooled"], guarded=max(c.values()))
    return critical, detail


def run(out, rep):
    begin = time.monotonic()
    y = observed_counts(True)
    sizes = y.sum(axis=1)
    tr, ca, te = divide(selected("target", split=True), "block")
    require(
        np.array_equal(np.unique(tr.block), [0, 1]) and np.array_equal(np.unique(te.block), [4, 5]),
        "Training or validation blocks changed",
    )
    search = Search(Response(tr, len(y)))
    critical, detail = calibrate(search, ca, sizes, rep)
    write(detail, "guard_thresholds", out)
    obs = search.score(y.ravel())
    rows = []
    for j, (name, test) in enumerate(
        [
            ("full", te),
            ("first", te[te.block.eq(4)]),
            ("second", te[te.block.eq(5)]),
            ("sky_a", te[te.half.eq(0)]),
            ("sky_b", te[te.half.eq(1)]),
        ]
    ):
        response = Response(test, len(y))
        laws = NULL_LAWS + SIGNALS + (STRESS if j == 0 else ())
        for i, law in enumerate(laws):
            seed = [SEED, 2, i] if j == 0 else [261223351, j, i]
            surveys = draw_surveys(np.random.default_rng(seed), response.prob(law), sizes, rep)
            vals = search.score(surveys)
            for k in KEYS:
                cuts = critical[k]
                a = cuts["pooled"]
                b = max(cuts.values())
                f = np.mean(vals[k] > b)
                lo, hi = limits(f, rep)
                rows.append(
                    dict(
                        validation=name,
                        truth=law.name,
                        test=k,
                        original_cut=a,
                        guarded_cut=b,
                        observed=obs[k][0],
                        replicates=rep,
                        original_rate=np.mean(vals[k] > a),
                        guarded_rate=f,
                        lo=lo,
                        hi=hi,
                    )
                )
        print(name, "completed in", round(time.monotonic() - begin, 1), "s", flush=True)
    table = pd.DataFrame(rows)
    write(table, "guard_rates", out)
    summary = []
    for (name, test), a in table.groupby(["validation", "test"]):
        null = [x.name for x in NULL_LAWS if test != "feature" or x.family == "smooth"]
        n = a[a.truth.isin(null)]
        s = dict(
            validation=name,
            test=test,
            guarded_cut=n.guarded_cut.iloc[0],
            original_cut=n.original_cut.iloc[0],
            worst_null=n.guarded_rate.max(),
            worst_original=n.original_rate.max(),
            worst_case=n.loc[n.guarded_rate.idxmax(), "truth"],
            observed=n.observed.iloc[0],
            replicates=rep,
        )
        for law in ("linear_x2", "linear_x5", "linear_peak_only", "period_1400_x2", "flat"):
            s[law] = a.loc[a.truth.eq(law), "guarded_rate"].item()
        summary.append(s)
    write(summary, "guard_summary", out)
    print(pd.DataFrame(summary).query("test=='linear'").to_string(index=False), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rep", type=int, default=4096)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    run(args.out, args.rep)
