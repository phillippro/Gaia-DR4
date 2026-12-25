"""Paired resampling of nearby schedules and observed stars with complete refitting."""
import argparse
from pathlib import Path
import time
import tempfile
from concave import compile_solver

import numpy as np
import pandas as pd

from components import NOISE, GROUPS, OUTPUT, load, write, require
from compare import CELLS, OPTIONS, Survey

REPS = 1024
SEED = 2026122476
PAIR = ("period", "period_line")
SCENARIOS = ("schedules", "stars", "both")
FLDS = ("count", "conditional", "total", "expected")


def draws(data, j):
    """Stratified multinomial weights shared across the two noise prescriptions."""
    sched, obs = (np.random.default_rng([SEED, j, i]) for i in range(2))
    cells = data["cell"]
    n = data["n"]
    if j == 0:
        return np.ones((12, 128)) / 128.0, np.ones(len(cells))
    weights = sched.multinomial(128, np.full(128, 1.0 / 128), size=12) / 128.0
    hits = np.zeros(len(cells))
    for c in CELLS:
        ix = np.flatnonzero(cells == c)
        counts = np.r_[np.ones(len(ix)), n[c] - len(ix)].astype(float)
        hits[ix] = obs.multinomial(n[c], counts / n[c])[:-1]
    return weights, hits


def compare(survey, solver=None):
    held = np.zeros((12, len(FLDS)))
    extra = np.zeros((2, 3))
    gap = 0.0
    for fold in (0, 1):
        scores = []
        take = CELLS % 2 == fold
        for model in PAIR:
            best = survey.search(fold, model, OPTIONS["primary"], solver=solver)
            gap = max(gap, best[0].gap)
            scores.append(survey.evaluate(best, fold)[take])
            if model == "period_line":
                extra[fold] = best[0].fractions[:, 2]
        held[take] = scores[1] - scores[0]
    q = held.sum(0)
    ans = dict(zip(FLDS, q))
    ans["gap"] = gap
    for g, group in enumerate(GROUPS):
        ans[group] = held[CELLS // 4 == g, 2].sum()
        ans["fit0_" + group] = extra[1, g]
        ans["fit1_" + group] = extra[0, g]
    for fold in (0, 1):
        ans["sky" + str(fold)] = held[CELLS % 2 == fold, 2].sum()
    return ans


def refits(data, j, solver=None):
    wt, hits = draws(data, j)
    logs = data["logs"][0]
    for noise, rate in zip(NOISE, data["rate"]):
        resampled = np.einsum("ij,ijz->iz", wt, rate)
        for origin in SCENARIOS if j else ("reference",):
            q = resampled if origin in ("schedules", "both") else rate.mean(1)
            star = hits if origin in ("stars", "both") else None
            try:
                row = compare(Survey(data, logs, q, star), solver)
            except Exception:
                print("Inspect", j, noise, origin, flush=True)
                raise
            yield dict(noise=noise, sample=origin, draw=j, **row)


def summary(a):
    base = a[a.draw == 0].set_index("noise")
    for (noise, source), r in a[a.draw > 0].groupby(["noise", "sample"]):
        for key in [
            "total",
            "count",
            "conditional",
            "sky0",
            "sky1",
            *GROUPS,
            *[f"fit{fold}_{g}" for fold in (0, 1) for g in GROUPS],
        ]:
            v = r[key].to_numpy()
            n = len(v)
            p = (v > 1.0e-8).mean()
            values = np.quantile(v, [0.025, 0.16, 0.50, 0.84, 0.975])
            yield dict(
                noise=noise,
                sample=source,
                quantity=key,
                n=n,
                reference=base.loc[noise, key],
                mean=v.mean(),
                positive=p,
                mc_error=np.sqrt(p * (1.0 - p) / n),
                **dict(zip(["p025", "p16", "p50", "p84", "p975"], values)),
            )


def run(data, out, reps=REPS, scratch=None, solver=None):
    start = time.monotonic()
    entries = []
    if scratch is not None:
        scratch.mkdir(exist_ok=True, parents=True)
    for first in range(0, reps + 1, 16):
        stop = min(first + 16, reps + 1)
        save = None if scratch is None else scratch / f"bootstrap_{first:04}_{stop:04}.tsv"
        if save is not None and save.exists():
            a = pd.read_table(save, float_precision="round_trip")
        else:
            a = pd.DataFrame([r for j in range(first, stop) for r in refits(data, j, solver)])
            if save is not None:
                temp = save.with_suffix(".tmp")
                a.to_csv(temp, index=False, sep="\t")
                temp.replace(save)
        require(a.draw.min() == first and a.draw.max() == stop - 1, "Check checkpoint")
        entries.append(a)
        print(
            "Bootstraps",
            stop - 1,
            "of",
            reps,
            "elapsed",
            round(time.monotonic() - start, 1),
            flush=True,
        )
    a = pd.concat(entries, ignore_index=True)
    require(
        len(a) == reps * 6 + 2 and not a.duplicated(["noise", "sample", "draw"]).any(),
        "Check replicates",
    )
    np.testing.assert_allclose(a.total, a.sky0 + a.sky1, atol=1.0e-8)
    np.testing.assert_allclose(a.total, a[list(GROUPS)].sum(1), atol=1.0e-8)
    np.testing.assert_allclose(a.total, a["count"] + a.conditional, atol=1.0e-8)
    write(a, "resamples", out)
    write(list(summary(a)), "stability", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--reps", type=int, default=REPS)
    p.add_argument("--scratch", type=Path, help="New directory, or resume an identical computation")
    p.add_argument("--scipy", action="store_true", help="Disable the optional fast optimizer")
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as work:
        solve = None if a.scipy else compile_solver(work)
        run(load(a.cache), a.out, a.reps, a.scratch, solve)
