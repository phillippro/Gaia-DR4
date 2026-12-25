"""Pointwise sensitivity to peak width, eccentricity and luminous binary dilution.

See peak_stress.md. The fits already include non-detections. This additional
experiment conditions on the six measured detection totals throughout.
"""
import argparse
import ctypes
import time
from pathlib import Path

import numpy as np
import pandas as pd

from audit import GROUPS, OUTPUT, observed, require, write
from compatibility import loss
from conditional import FixedMargins, smoothed
from gilbert import tables
from gilbert_response import Curve, catalogue
from model import BASELINES, LAW, Law, Response, WIDTHS, observed_counts
from peaks import multiple_modes, density
from power import divide, quantile95
from volume_catalogue import observed as nearby, sample_frame
from volume_power import period_counts

CASES = ("target", "survey")
BACKGROUNDS = ("synthetic", "residual")
TESTS = [(1.0, 0.0)] + [(height, w) for height in (2.0, 5.0) for w in WIDTHS]
NREP = 2048


def scenarios(case):
    shares = (0.0, 0.1, 0.3, 0.5) if case == "target" else (0.0, 0.001, 0.005)
    for share in shares:
        yield "flat", share
    for name in ("mass_mix", "ratio_mix"):
        for share in (0.0, shares[2]):
            yield name, share


def selected_inputs(data, noise):
    selected = []
    for frame in data:
        a = frame.loc[frame.noise.eq(noise) & frame.selected].copy()
        a["stratum"] = a.stratum // 2
        require(a.groupby("stratum").size().size == 6, "Missing period cell")
        selected.append(a.reset_index(drop=True))
    return selected


def measured(case):
    if case == "target":
        v = observed()
        y = observed_counts(True)
    else:
        v = nearby(sample_frame()[0])
        y = period_counts(v, True)
    modes = [multiple_modes(v.loc[v.group.eq(g), "days"].to_numpy()[None, :])[0] for g in GROUPS]
    require(y.shape == (6, 9) and y.sum() == len(v), "Incorrect observation grouping")
    return y, modes[2] / modes[0]


def reweight(frame, curve):
    x = frame.copy()
    w = curve.weight(x.true_mj.to_numpy(), x.host_msun.to_numpy(), x.true_e.to_numpy())
    x["area"] = w * x.area
    return x


def selected_share(case, u, twins, counts):
    # Survey twin area has the stratum expansion weight N_h/128 already.
    # Each block integrates the same log-period range once per star.
    if case == "target":
        return np.full(len(counts), u)
    count = np.bincount(twins.stratum, twins.area, minlength=len(counts))
    value = u * count / (np.log(80.0) * twins.block.nunique() * counts)
    require(
        np.all((value >= 0) & (value <= 1)), "Twin injection predicts more than the whole count"
    )
    return value


class Fold:
    def __init__(self, case, u, signal, twins, counts):
        self.dark = Response(signal, 6)
        self.binary = Response(twins, 6)
        self.share = selected_share(case, u, twins, counts)
        self.background = smoothed(self.binary, LAW["flat"])

    def prob(self, law):
        a = self.share[:, None]
        return (1.0 - a) * smoothed(self.dark, law) + a * self.background

    def empirical(self, law):
        def piece(response, weight, f):
            total = np.bincount(response.group, weight, minlength=6)
            require(np.all(total > 0.0), "No supported trial")
            return weight * (f / total)[response.group]

        dark = piece(self.dark, self.dark.weight(law), 1.0 - self.share)
        bright = piece(self.binary, self.binary.area, self.share)
        w = np.r_[dark, bright]
        g = np.r_[self.dark.group, self.binary.group]
        np.testing.assert_allclose(np.bincount(g, w), 1.0, rtol=1.0e-11)
        return np.r_[self.dark.fitted, self.binary.fitted], g, w


def predict_modes(fold, law, y, measured_ratio, rep, seed):
    p, g, w = fold.empirical(law)
    sizes = y.sum(1)
    modes = []
    samples = []
    rng = np.random.default_rng(seed)
    for i in (0, 2, 4):
        part = (g // 2) == i // 2
        xx, dd = density(p[part], w[part] * sizes[g[part]])
        modes.append(xx[np.argmax(dd)])
        if i == 2:
            continue
        z = []
        for j in (i, i + 1):
            take = g == j
            z.append(rng.choice(p[take], size=(rep, sizes[j]), p=w[take] / w[take].sum()))
        periods = np.hstack(z)
        samples.append(
            np.concatenate([multiple_modes(periods[k : k + 128]) for k in range(0, rep, 128)])
        )
    ratio = samples[1] / samples[0]
    lo, median, hi = np.quantile(ratio, [0.025, 0.5, 0.975])
    return dict(
        mode_low=modes[0],
        mode_mid=modes[1],
        mode_high=modes[2],
        ratio=modes[2] / modes[0],
        lo=lo,
        median=median,
        hi=hi,
        data_ratio=measured_ratio,
        at_or_below=int((ratio <= measured_ratio).sum()),
    )


def fit_point(engine, ca, te, y, height, width, rep, seed):
    m = engine.meta
    mask = (
        m.family.eq("smooth")
        if height == 1
        else (
            m.family.eq("linear")
            & m.centre.eq(2.7)
            & m.width.eq(width)
            & m.strength.eq(height - 1.0)
        )
    )
    ix = np.flatnonzero(mask)
    require(len(ix) == 4 and set(m.trend.iloc[ix]) == set(BASELINES), "Wrong comparison bank")
    measured_loss = loss(engine, y.ravel(), ix).item()
    checks = []
    for j, trend in enumerate(BASELINES):
        law = Law(
            "specified",
            "linear" if height > 1 else "smooth",
            width=width or 0.075,
            strength=height - 1.0,
            trend=trend,
        )
        i = ix[m.trend.iloc[ix].to_numpy() == trend].item()
        reference = engine.p[i].reshape(y.shape)
        # Independent sum of weights for the training mixture is checked in run().
        require(np.allclose(reference.sum(1), 1.0), "Bad mixture")
        cal, test = [
            loss(engine, engine.sample(part.prob(law), rep, [*seed, j, k]), ix)
            for k, part in enumerate((ca, te))
        ]
        checks.append((trend, quantile95(cal), test))
    critical = max(v[1] for v in checks)
    details = []
    for trend, p95, test in checks:
        details.append(
            dict(
                trend=trend,
                p95=p95,
                val_exceed=int((test >= measured_loss - 1.0e-8).sum()),
                val_tail=(1 + (test >= measured_loss - 1.0e-8).sum()) / (rep + 1),
                error=np.mean(test > critical + 1.0e-8),
            )
        )
    result = dict(
        loss=measured_loss,
        critical=critical,
        crosses=int(measured_loss > critical + 1.0e-8),
        worst_rejection=max(r["error"] for r in details),
        largest_tail=max(r["val_tail"] for r in details),
    )
    return result, details


def run(dest, rep, lib, parts=CASES, check=False):
    info = tables()
    main, extra, proportions = [], [], []
    start = time.monotonic()
    for case in parts:
        data = catalogue(case)
        y, ratio = measured(case)
        totals = y.sum(1)
        for noise in BACKGROUNDS:
            signals, twins = selected_inputs(data, noise)
            bright = divide(twins, "block")
            for variant, u in scenarios(case):
                head = dict(case=case, noise=noise, eccentricity=variant, twins=u)
                signal = reweight(signals, Curve(info, variant))
                dark = divide(signal, "block")
                folds = [
                    Fold(case, u, d, t, totals) for d, t in zip(dark + [signal], bright + [twins])
                ]
                tr, ca, te, all_draws = folds
                for group, fold in zip(("train", "calibrate", "validate", "all"), folds):
                    for j, share in enumerate(fold.share):
                        proportions.append(
                            dict(
                                **head,
                                subset=group,
                                stratum=j,
                                observed=totals[j],
                                share=share,
                                twin_count=totals[j] * share
                            )
                        )
                if check:
                    print(
                        case,
                        noise,
                        variant,
                        u,
                        "range",
                        min(v.share.min() for v in folds),
                        max(v.share.max() for v in folds),
                        flush=True,
                    )
                    continue
                engine = FixedMargins(tr.dark, y, lib, background=tr.background, fraction=tr.share)
                meta = engine.meta
                for i, (height, width) in enumerate(TESTS):
                    key = dict(**head, height=height, width=width, replicates=rep)
                    seed = [261224008, CASES.index(case), BACKGROUNDS.index(noise), i]
                    law = Law(
                        "reference",
                        "linear" if height > 1.0 else "smooth",
                        strength=height - 1.0,
                        width=width or 0.075,
                    )
                    mask = (
                        meta.family.eq(law.family)
                        & meta.trend.eq("flat")
                        & meta.strength.eq(height - 1.0)
                    )
                    if height > 1.0:
                        mask &= meta.centre.eq(2.7) & meta.width.eq(width)
                    np.testing.assert_allclose(
                        engine.p[np.flatnonzero(mask).item()].reshape(6, 9),
                        tr.prob(law),
                        atol=1.0e-12,
                        rtol=1.0e-11,
                    )
                    prediction = predict_modes(all_draws, law, y, ratio, rep, [*seed, 11])
                    fit, detail = fit_point(engine, ca, te, y, height, width, rep, seed)
                    main.append(dict(**key, **prediction, **fit))
                    extra.extend(dict(**key, **a) for a in detail)
                print(
                    case,
                    noise,
                    variant,
                    u,
                    "heights and widths",
                    len(main),
                    "elapsed",
                    round(time.monotonic() - start, 1),
                    flush=True,
                )
        del data
    if check:
        return
    write(main, "peak_stress", dest)
    write(extra, "peak_stress_checks", dest)
    write(proportions, "peak_stress_shares", dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    parser.add_argument("--rep", type=int, default=NREP)
    parser.add_argument("--lib", type=Path)
    parser.add_argument("--cases", nargs="+", choices=CASES, default=CASES)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    if (
        not args.check_only
        and args.out.resolve() == OUTPUT.resolve()
        and (args.rep != NREP or tuple(args.cases) != CASES)
    ):
        parser.error("Use --out for a reduced calculation.")
    run(
        args.out,
        args.rep,
        ctypes.CDLL(str(args.lib.resolve())) if args.lib else None,
        args.cases,
        args.check_only,
    )
