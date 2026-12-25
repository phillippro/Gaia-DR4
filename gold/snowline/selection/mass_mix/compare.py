"""Check for a moving component after fitting a common period feature."""
import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from components import NOISE, BASELINES, INDEX, PRIOR, GROUPS, OUTPUT, load, write, require
from concave import maximize

CELLS = np.arange(12)
MODELS = {
    "smooth": (),
    "period": ("period",),
    "radius": ("radius",),
    "line": ("linear",),
    "period_radius": ("period", "radius"),
    "period_line": ("period", "linear"),
}


@dataclass(frozen=True)
class Option:
    width: float = 0.075
    twin: str = "free"
    priors: tuple = PRIOR[:2]
    run: int = 0


OPTIONS = {
    "primary": Option(),
    "narrow": Option(width=0.045),
    "broad": Option(width=0.12),
    "no_twins": Option(twin="absent"),
    "separate_twins": Option(twin="by_mass"),
    **{k: Option(priors=(k,)) for k in PRIOR},
    "orbits_a": Option(run=1),
    "orbits_b": Option(run=2),
}


def choices(name, option):
    for prior in option.priors:
        for baseline in BASELINES:
            cols = [INDEX[prior, baseline, 0.0]]
            cols.extend(INDEX[prior, f, option.width] for f in MODELS[name])
            yield prior, baseline, cols + [-2, -1]


def subset(fold):
    return np.ones(len(CELLS), dtype=bool) if fold < 0 else (CELLS % 2 != fold)


class Survey:
    """Condense all non-detections in a given cell to a single likelihood row."""

    def __init__(self, data, log_values, rates, multiplicities=None):
        self.n = data["n"]
        self.cell = data["cell"]
        self.rate = rates
        n = len(self.cell)
        if multiplicities is None:
            multiplicities = np.ones(n)
        self.hits = multiplicities
        self.k = np.bincount(self.cell, weights=multiplicities, minlength=12)
        self.mass = np.r_[self.cell, CELLS]
        self.count = np.r_[self.hits, self.n - self.k]
        # This common per-star log shift is restored in absolute score checks.
        a = self.shift = log_values.max(axis=1)
        self.design = np.vstack([np.exp(log_values - a[:, None]), 1.0 - rates])
        if (rates < 0.0).any() or rates.max() >= 1.0 or (self.count < 0.0).any():
            raise ValueError("Invalid selection or observed frequencies")
        if not np.isfinite(self.design).all():
            raise ValueError("Invalid likelihood")

    def search(self, fold, name, opt, record=None, solver=None):
        mask = subset(fold)
        weights = self.count * mask[self.mass]
        high = -np.inf
        for prior, base, cols in choices(name, opt):
            z = maximize(self.design[:, cols], self.mass, weights, opt.twin, solver=solver)
            if record is not None:
                record.append(
                    dict(
                        model=name,
                        fold=fold,
                        prior=prior,
                        trend=base,
                        score=z.score,
                        gap=z.gap,
                        evaluations=z.evaluations,
                    )
                )
            if z.score > high:
                high = z.score
                best = (z, prior, base, cols)
        return best

    def evaluate(self, best, fold):
        fit, _, _, cols = best
        q = fit.fractions[CELLS // 4]
        prob = (q * self.rate[:, cols]).sum(1)
        # Per-orbit likelihood in units of this star's log-flat companion fit.
        fitted = np.einsum("ij,ij->i", q[self.cell], self.design[: len(self.hits), cols])
        if fitted.min() <= 0.0 or prob.min() <= 0.0:
            raise ArithmeticError("Zero predictive probability")
        restored = np.bincount(
            self.cell, weights=self.hits * (self.shift + np.log(fitted)), minlength=12
        )
        missed = (self.n - self.k) * np.log1p(-prob)
        counts = self.k * np.log(prob) + missed
        conditional = restored - self.k * np.log(prob)
        total = restored + missed
        mask = subset(fold)
        training = total[mask].sum() - (self.hits * mask[self.cell]) @ self.shift
        if abs(training - fit.score) > 5.0e-7:
            raise ArithmeticError("Frozen fit changed")
        return np.stack([counts, conditional, total, self.n * prob], axis=1)


def population_rows(fit, head):
    z, prior, base, cols = fit
    names = ["smooth", *MODELS[head["model"]], "twin", "empty"]
    for g, group in enumerate(GROUPS):
        fractions = dict.fromkeys(("smooth", "linear", "radius", "period", "twin", "empty"), 0.0)
        fractions.update(dict(zip(names, z.fractions[g])))
        dark = sum(fractions[k] for k in ("smooth", "period", "radius", "linear"))
        share = fractions["linear"] / dark if dark > 0.0 else np.nan
        yield dict(
            **head,
            prior=prior,
            trend=base,
            group=group,
            dark=dark,
            linear_dark_share=share,
            gap=z.gap,
            **fractions
        )


def details(data, noise, name, setting, curves, estimates, diag):
    opt = OPTIONS[setting]
    survey = Survey(data, data["logs"][opt.run], data["rate"][NOISE.index(noise)].mean(1))
    trials = []
    for fold in (-1, 0, 1):
        head = dict(noise=noise, setting=setting, model=name, fold=fold)
        best = survey.search(fold, name, opt, trials)
        values = survey.evaluate(best, fold)
        estimates.extend(population_rows(best, head))
        for j, (a, b, c, e) in enumerate(values):
            curves.append(
                dict(
                    **head,
                    group=GROUPS[j // 4],
                    cell=j,
                    train=int(subset(fold)[j]),
                    stars=survey.n[j],
                    selected=int(survey.k[j]),
                    expected=e,
                    counts=a,
                    conditional=b,
                    total=c
                )
            )
    diag.extend(dict(noise=noise, setting=setting, **r) for r in trials)


def differences(curves):
    keys = ["noise", "setting", "fold", "cell", "group"]
    vals = ["counts", "conditional", "total"]
    ref = curves[curves.model == "period"].set_index(keys)
    require(ref.index.is_unique and len(ref) * len(MODELS) == len(curves), "Check period fit")
    a = curves.join(ref[vals], on=keys, rsuffix="_ref")
    for key in vals:
        a[key] = a[key] - a[key + "_ref"]
    np.testing.assert_allclose(a.counts + a.conditional, a.total, atol=1.0e-9)
    keys = ["noise", "setting", "model"]
    a = a[(a.train == 0) | (a.fold == -1)].copy()
    a["sample"] = a.fold.map({-1: "whole", 0: "sky0", 1: "sky1"})
    keep = vals + ["stars", "selected", "expected"]
    blocks = []
    for frame in [a, a[a.fold >= 0].assign(sample="held_out")]:
        det = frame.groupby(keys + ["sample", "group"], as_index=False)[keep].sum()
        allgroups = frame.groupby(keys + ["sample"], as_index=False)[keep].sum()
        blocks.extend([det, allgroups.assign(group="all")])
    out = pd.concat(blocks, ignore_index=True)
    z = out[
        (out["sample"] == "whole")
        & (out.group == "all")
        & out.model.isin(["period_line", "period_radius"])
    ]
    require(z.total.min() > -1.0e-4, "Nested fit lost training likelihood")
    return out


def calculate(data, out, settings=tuple(OPTIONS)):
    curves, estimates, diag = [], [], []
    for noise in NOISE:
        for opt in settings:
            for m in MODELS:
                details(data, noise, m, opt, curves, estimates, diag)
            print(noise, opt, "complete", flush=True)
    a = pd.DataFrame(curves)
    contrasts = differences(a)
    write(a, "cells", out)
    write(estimates, "fractions", out)
    write(diag, "optima", out)
    write(contrasts, "predictions", out)
    print(
        contrasts[
            (contrasts["sample"] == "held_out")
            & (contrasts.group == "all")
            & (contrasts.model == "period_line")
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--settings", nargs="+", choices=OPTIONS, default=tuple(OPTIONS))
    args = p.parse_args()
    calculate(load(args.cache), args.out, args.settings)
