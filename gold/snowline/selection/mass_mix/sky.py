"""Reassign all census stars and schedule stars to disjoint sky areas.

Try every six-region versus six-region split. Separately hold out each
region, including a grid of common periods chosen on the training sky.
The overlapping trials measure sensitivity to partition choice.
"""
import argparse
from itertools import combinations
from pathlib import Path
import tempfile
import time

import numpy as np
import pandas as pd
import components as comp
from compare import Survey, OPTIONS, CELLS
from concave import compile_solver
from model import HALF, CENTRES, A1400, Law
from volume import parent, sample

REGIONS = np.arange(12)
REFERENCE = tuple(sorted(HALF))
OVERLAP = ("period", "period_line")
WEIGHTING = ("design", "regional")
LABELS = ("counts", "conditional", "total", "low", "mid", "high")
PERIODS = (A1400,) + tuple(x for x in CENTRES if x != A1400)
SPEC = tuple(
    (v, Law("sky_period", "period", c, 0.075, np.inf, prior=v))
    for c in PERIODS
    for v in comp.PRIOR[:2]
)
PRIMARY = np.array([comp.INDEX[v, "period", 0.075] for v in comp.PRIOR[:2]])


def partitions():
    # The two prediction directions are both scored. Include region 0 on
    # the first side to count each unordered partition exactly once.
    return [(0,) + q for q in combinations(range(1, 12), 5)]


def bitmask(faces):
    return sum(1 << int(i) for i in faces)


def extra(data):
    """Compute new unit-normalized period components, retaining both nuisance priors."""
    sid, h, draws, meta = comp.posteriors("survey")
    np.testing.assert_array_equal(data["source"], sid)
    metrics = {key: meta[:, :, j] for j, key in enumerate(comp.SUMMARY)}
    w = comp.weights(h, draws, SPEC)
    _, (ld, lt, ln) = next(comp.integrated(metrics, w))
    alt = ld.T
    base = data["logs"][0]
    np.testing.assert_allclose(base[:, PRIMARY], alt[:, :2], rtol=1.0e-11, atol=1.0e-11)
    np.testing.assert_allclose(base[:, -2:], np.column_stack((lt, ln)), rtol=1.0e-11)
    x = comp.trials(), comp.trials(profile="twins")
    rate = np.stack([comp.schedule(noise, x, SPEC) for noise in comp.NOISE])
    np.testing.assert_allclose(data["rate"][..., PRIMARY], rate[..., :2], rtol=1.0e-12)
    np.testing.assert_allclose(data["rate"][..., -2:], rate[..., -2:])
    # The original shapes are unchanged. Append the optional common
    # positions only for the tests refitting the shared period.
    return np.column_stack((base, alt)), np.concatenate((data["rate"], rate[..., :-2]), axis=-1)


class Regions:
    def __init__(self, data, rate):
        h = parent()
        h = h[h.eligible].copy()
        count = np.bincount(6 * h.sky + h.stratum // 2, minlength=72).reshape(12, 6)
        np.testing.assert_array_equal(np.bincount(h.stratum), data["n"])
        d = h.set_index("source_id").loc[data["source"]]
        np.testing.assert_array_equal(d.stratum, data["cell"])
        self.face = d.sky.to_numpy()
        self.bin = d.stratum.to_numpy() // 2
        self.n = count
        self.hit = np.bincount(6 * self.face + self.bin, minlength=72).reshape(12, 6)
        a = sample().sort_values(["stratum", "star"]).reset_index(drop=True)
        sid = h.set_index("source_id").loc[a.source_id]
        np.testing.assert_array_equal(a.sky, sid.sky)
        np.testing.assert_array_equal(a.stratum, sid.stratum)
        np.testing.assert_array_equal(a.stratum, np.repeat(np.arange(12), 128))
        np.testing.assert_allclose(a.weight, data["n"][a.stratum] / 128.0, rtol=2.0e-11)
        key = (6 * a.sky + a.stratum // 2).to_numpy()
        m = np.bincount(key, minlength=72)
        if min(m) < 1:
            raise ValueError("Empty schedule cell")
        self.m = m.reshape(12, 6)
        self.base = rate.shape[-1] - len(SPEC)
        if self.base != data["rate"].shape[-1]:
            raise ValueError("Wrong period components")
        r = rate.reshape(2, 1536, -1).transpose(1, 0, 2)
        self.total = {}
        self.den = {}
        self.effective = {}
        # Condition the second set of weights on each separate regional count.
        for scheme, wt in zip(WEIGHTING, (a.weight.to_numpy(), (count.ravel() / m)[key])):
            b = np.zeros((72, 2, r.shape[-1]))
            np.add.at(b, key, wt[:, None, None] * r)
            self.total[scheme] = b.reshape(12, 6, 2, -1)
            self.den[scheme] = np.bincount(key, wt).reshape(12, 6)
            self.effective[scheme] = np.bincount(key, wt * wt).reshape(12, 6)
        np.testing.assert_allclose(self.den["regional"], count, rtol=1.0e-12)
        check, q, _ = self.divide(REFERENCE, "design")
        np.testing.assert_array_equal(check["n"], data["n"])
        np.testing.assert_array_equal(check["cell"], data["cell"])
        np.testing.assert_allclose(
            q[:, :, : self.base], data["rate"].mean(2), rtol=5.0e-12, atol=1.0e-14
        )

    def rows(self):
        for face in REGIONS:
            for c in range(6):
                yield dict(
                    region=face,
                    group=comp.GROUPS[c // 2],
                    near=c % 2,
                    n=self.n[face, c],
                    k=self.hit[face, c],
                    schedules=self.m[face, c],
                    design_total=self.den["design"][face, c],
                    regional_total=self.den["regional"][face, c],
                )

    def divide(self, first, scheme):
        # The first set is coded as sky half zero for compatibility with
        # the earlier two-region fit. No source can change side by model.
        take = np.isin(REGIONS, first)
        if not take.any() or take.all() or take.sum() != len(first):
            raise ValueError("Invalid sky partition")
        side = np.stack([take, ~take], axis=1)

        def reduce(array):
            return np.einsum("fs,fc...->cs...", side, array).reshape((12,) + array.shape[2:])

        part = dict(n=reduce(self.n), cell=self.bin * 2 + (~take[self.face]).astype(int))
        denom = reduce(self.den[scheme])
        means = reduce(self.total[scheme]) / denom[:, None, None]
        neff = denom ** 2 / reduce(self.effective[scheme])
        if np.any(means < 0.0) or np.any(means >= 1.0) or min(neff) < 1.0:
            raise ArithmeticError("Inspect finite response support")
        return part, means.transpose(1, 0, 2), neff


def period_design(vals, j):
    v = vals[:, : -len(SPEC)].copy()
    k = v.shape[1] + 2 * j
    v[:, PRIMARY] = vals[:, k : k + 2]
    return v


def fit_fold(part, logs, rates, fold, free, solver):
    """Fit each competing model and choose its common period by absolute training score."""
    test = CELLS % 2 == fold
    best = {}
    fixed = {}
    candidates = []
    gap = 0.0
    for j, centre in enumerate(PERIODS if free else PERIODS[:1]):
        survey = Survey(part, period_design(logs, j), period_design(rates, j))
        for model in OVERLAP:
            z = survey.search(fold, model, OPTIONS["primary"], solver=solver)
            values = survey.evaluate(z, fold)
            # Per-star constant shifts in the optimizer change with the
            # trial period, so compare the fully restored log scores.
            score = values[~test, 2].sum()
            label = dict(
                model=model,
                days=365.25 * centre ** 1.5,
                train=score,
                prior=z[1],
                trend=z[2],
                gap=z[0].gap,
                max_period_fraction=z[0].fractions[:, 1].max(),
            )
            if free:
                candidates.append(label)
            gap = max(gap, z[0].gap)
            if j == 0:
                fixed[model] = (values, label)
            if j == 0 or score > best[model][1]["train"]:
                best[model] = (values, label)

    def result(models):
        a, b = [models[k] for k in OVERLAP]
        v = (b[0] - a[0])[test]
        assert np.isclose(v[:, 0].sum() + v[:, 1].sum(), v[:, 2].sum(), atol=1.0e-8)
        delta = {k: f for k, f in zip(LABELS, np.r_[v[:, :3].sum(0), v[:, 2].reshape(3, 2).sum(1)])}
        if b[1]["train"] < a[1]["train"] - 4.1e-5:
            raise ArithmeticError("Check nesting of fits")
        return dict(
            **delta,
            gap=gap,
            first_period=a[1]["days"],
            second_period=b[1]["days"],
            first_prior=a[1]["prior"],
            second_prior=b[1]["prior"],
            first_trend=a[1]["trend"],
            second_trend=b[1]["trend"],
            train_difference=b[1]["train"] - a[1]["train"]
        )

    return result(fixed), result(best) if free else None, candidates


def summarize(folds, splits):
    keys = ["noise", "weight", "scheme", "centre"]
    primary = splits.assign(scheme="halves", centre="fixed")
    # With one region held out, all twelve rows jointly score the whole
    # sample once. Also give the two predictions under the original partition.
    d = folds[folds.scheme != "halves"]
    sums = d.groupby(keys, as_index=False)[list(LABELS)].sum()
    for (noise, weight, scheme, centre), rows in pd.concat([primary, sums]).groupby(keys):
        for key in LABELS:
            values = rows[key].to_numpy()
            yield dict(
                noise=noise,
                weight=weight,
                scheme=scheme,
                centre=centre,
                quantity=key,
                n=len(values),
                mean=values.mean(),
                positive=(values > 1.0e-8).mean(),
                minimum=values.min(),
                p025=np.quantile(values, 0.025),
                median=np.median(values),
                p975=np.quantile(values, 0.975),
                maximum=values.max(),
            )


def verify(folds, splits, centres, base):
    """Check every original sky score and completeness of the spatial partitions."""
    reference = pd.read_table(base / "predictions.tsv")
    if len(splits) != 462 * 4 or len(centres) != 14 * 4 * 2 * 8:
        raise ValueError("Incomplete spatial runs")
    for (noise, w), q in splits.groupby(["noise", "weight"]):
        if q.split.nunique() != 462 or q.index.duplicated().any():
            raise ValueError("Duplicated split")
        v = folds[(folds.noise == noise) & (folds.weight == w)]
        for scheme, n in (("original", 2), ("one_out", 12)):
            for centre in ("fixed", "trained"):
                a = v[(v.scheme == scheme) & (v.centre == centre)]
                if len(a) != n or a.stars.sum() != 339385 or a.hits.sum() != 448:
                    raise ValueError("Lost members in spatial fits")
        if w == "design":
            for fold in (0, 1):
                a = v[(v.scheme == "original") & (v.centre == "fixed") & (v.fold == fold)].iloc[0]
                b = reference[
                    (reference.noise == noise)
                    & (reference.setting == "primary")
                    & (reference.model == "period_line")
                    & (reference["sample"] == "sky" + str(fold))
                ]
                b = b.set_index("group")
                for key in LABELS:
                    value = b.loc[key, "total"] if key in comp.GROUPS else b.loc["all", key]
                    np.testing.assert_allclose(a[key], value, rtol=0.0, atol=3.0e-5)
    np.testing.assert_allclose(folds.total, folds.counts + folds.conditional, rtol=0.0, atol=1.0e-8)
    np.testing.assert_allclose(
        folds.total, folds.low + folds.mid + folds.high, rtol=0.0, atol=1.0e-8
    )


def run(data, out, solver=None):
    start = time.monotonic()
    out.mkdir(exist_ok=True, parents=True)
    logs, rates = extra(data)
    regions = Regions(data, rates)
    comp.write(list(regions.rows()), "sky_cells", out)
    print("Checked region denominators and common-period components", flush=True)
    designs = partitions() + [(int(i),) for i in REGIONS]
    records = []
    splits = []
    options = []
    for idx, first in enumerate(designs):
        one = len(first) == 1
        scheme = "one_out" if one else "original" if first == REFERENCE else "halves"
        free = scheme != "halves"
        for weight in WEIGHTING:
            part, q, neff = regions.divide(first, weight)
            for noise, rate in zip(comp.NOISE, q):
                pair = []
                for fold in (0,) if one else (0, 1):
                    mask = CELLS % 2 == fold
                    held = bitmask(first) if fold == 0 else (4095 ^ bitmask(first))
                    head = dict(
                        noise=noise,
                        weight=weight,
                        split=bitmask(first),
                        scheme=scheme,
                        fold=fold,
                        held=held,
                        stars=part["n"][mask].sum(),
                        hits=mask[part["cell"]].sum(),
                        min_schedules=neff[mask].min(),
                    )
                    fixed, chosen, variants = fit_fold(part, logs, rate, fold, free, solver)
                    records.append(dict(**head, centre="fixed", **fixed))
                    pair.append(fixed)
                    if free:
                        records.append(dict(**head, centre="trained", **chosen))
                        options.extend(dict(**head, **s) for s in variants)
                if not one:
                    a, b = pair
                    splits.append(
                        dict(
                            noise=noise,
                            weight=weight,
                            split=bitmask(first),
                            original=int(first == REFERENCE),
                            gap=max(a["gap"], b["gap"]),
                            **{key: a[key] + b[key] for key in LABELS}
                        )
                    )
        if idx % 50 == 0 or free:
            print(
                idx + 1,
                "of",
                len(designs),
                scheme,
                "elapsed",
                round(time.monotonic() - start, 1),
                flush=True,
            )
    f, b, c = map(pd.DataFrame, (records, splits, options))
    verify(f, b, c, out if (out / "predictions.tsv").exists() else comp.OUTPUT)
    summary = pd.DataFrame(summarize(f, b))
    for frame, name in [
        (f, "sky_folds"),
        (b, "sky_splits"),
        (c, "sky_centres"),
        (summary, "sky_summary"),
    ]:
        comp.write(frame, name, out)
    print(
        summary[(summary.quantity == "total") & (summary.weight == "design")]
        .round(4)
        .to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, default=comp.OUTPUT)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        run(comp.load(args.cache), args.out, compile_solver(tmp))
