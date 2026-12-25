"""Does a specified moving enhancement predict the observed mass-period association?

Fix both margins within each relative sensitivity half. Profile the four smooth
trends at the specified amplitude. Repeat the complete competing-template search
on each new survey and assess the loss from imposing this particular feature.
"""
import argparse
import ctypes
from pathlib import Path
import time

import numpy as np

from audit import OUTPUT, require, write
from conditional import TAGS, smoothed, target_design
from model import BASELINES, STRENGTHS, Law, Response, selected, observed_counts
from power import EXPERIMENTS, quantile95

AMPLITUDES = (0.0, *STRENGTHS)


def subset(search, b):
    m = search.meta
    mask = (
        m.family.eq("smooth")
        if not b
        else (m.family.eq("linear") & m.centre.eq(2.7) & m.width.eq(0.075) & m.strength.eq(b))
    )
    q = np.flatnonzero(mask)
    require(
        len(q) == len(BASELINES) and set(m.trend.iloc[q]) == set(BASELINES),
        "Constrained templates do not span nuisance trends",
    )
    return q


def loss(search, y, ids):
    y = np.atleast_2d(y)
    best = search.score(y)["best"]
    optimal = np.einsum("ij,ij->i", y, search.logp[best])
    restricted = (y @ search.logp[ids].T).max(axis=1)
    require(np.min(optimal - restricted) > -1.0e-7, "Constrained likelihood beats global maximum")
    return np.where(optimal > restricted + 1.0e-9, 2 * (optimal - restricted), 0.0)


def test(tag, d, y, rep, lib, prepared=None):
    engine, ca, te, prior, idx = prepared or target_design(tag, d, y, lib)
    outputs = []
    summary = []
    for h, b in enumerate(AMPLITUDES):
        ix = subset(engine, b)
        measured = float(loss(engine, y.ravel(), ix)[0])
        max_cut = 0.0
        detail = []
        for j, s in enumerate(BASELINES):
            law = Law("constrained", "linear" if b else "smooth", strength=b, trend=s, prior=prior)
            ref = []
            for k, source in enumerate((ca, te)):
                p = smoothed(source, law)
                # For B=0 use the same simulations as conditional.py. This gives
                # an independent implementation check against the feature statistic.
                seed = [131222 + idx, k + 1, j] if b == 0.0 else [261223078, idx, h, k, j]
                mock = engine.sample(p, rep, seed)
                ref.append(loss(engine, mock, ix))
            cal, val = ref
            cut = quantile95(cal)
            max_cut = max(max_cut, cut)
            detail.append((s, cut, cal, val))
        summaries = []
        for s, cut, cal, val in detail:
            row = dict(
                experiment=tag,
                amplitude=b,
                height=1 + b,
                trend=s,
                prior=prior,
                observed=measured,
                replicates=rep,
                calibration_p95=cut,
                critical=max_cut,
                calibration_tail=(1 + np.sum(cal >= measured - 1.0e-8)) / (rep + 1),
                validation_tail=(1 + np.sum(val >= measured - 1.0e-8)) / (rep + 1),
                validation_p95=quantile95(val),
                false_rejection=np.mean(val > max_cut + 1.0e-8),
            )
            summaries.append(row)
            outputs.append(row)
        summary.append(
            dict(
                experiment=tag,
                amplitude=b,
                height=1 + b,
                observed=measured,
                critical=max_cut,
                crosses=int(measured > max_cut + 1.0e-8),
                replicates=rep,
                max_null_error=max(r["false_rejection"] for r in summaries),
                min_validation_tail=min(r["validation_tail"] for r in summaries),
                max_validation_tail=max(r["validation_tail"] for r in summaries),
            )
        )
    return outputs, summary


def run(out, rep, lib, tags):
    data = []
    results = []
    y = observed_counts(True)
    start = time.monotonic()
    for tag in tags:
        profile, noise, cut, split, _, _ = EXPERIMENTS[tag]
        a, b = test(tag, selected(profile, noise, cut, split), y, rep, lib)
        data.extend(a)
        results.extend(b)
        print(
            tag,
            "loss vs cut",
            [(q["height"], round(q["observed"], 1), round(q["critical"], 1)) for q in b],
            "elapsed",
            round(time.monotonic() - start, 1),
            flush=True,
        )
    write(data, "compatibility_detail", out)
    write(results, "compatibility", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rep", type=int, default=4096)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--lib", type=Path)
    p.add_argument("--experiments", nargs="+", default=TAGS, choices=TAGS)
    args = p.parse_args()
    lib = ctypes.CDLL(str(args.lib.resolve())) if args.lib else None
    run(args.out, args.rep, lib, args.experiments)
