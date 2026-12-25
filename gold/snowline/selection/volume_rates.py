"""Model the selected and absent outcomes on a counted frame. No occurrence interpretation."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr, xlogy

from audit import GROUPS, OUTPUT, P0, write, require
from model import LAW, Response, PERIOD_EDGES, NBIN, SLOPES
from native import MJ
from volume import VOLUME, N_PER_CELL, PARTS
from volume_power import trials
from volume_catalogue import sample_frame

CASES = (
    "flat",
    "period_1400_x2",
    "radius_x2",
    "linear_x2",
    "linear_x5",
    "quadratic_x5",
    "flat_main",
    "linear_x2_main",
    "flat_knee",
    "linear_x2_knee",
)
BACKGROUND = (
    ("none", False, 0.0),
    ("paired", True, 0.0),
    ("twins_001", True, 0.001),
    ("twins_005", True, 0.005),
)
LOG_P = np.log(8000.0 / 100.0)


def normalization(host, law):
    """Integral in ln period, ln companion mass at fixed M. Only constant baseline here."""
    from model import nuisance

    x = np.asarray(host)
    require(law.trend == "flat" and law.prior in ("main", "standard", "knee"), "Unsupported law")
    lo, hi = (5.0, 20.0) if law.prior == "main" else (2.0, 50.0)
    area = np.log(hi / lo)
    if law.family == "smooth":
        return np.full(len(x), LOG_P * area)
    # Analytic Gaussian integral over ln P, Gauss-Legendre integration over ln m.
    v, q = np.polynomial.legendre.leggauss(24)
    m = lo * np.exp(area * (v + 1) / 2)
    mass, star = np.broadcast_arrays(m[None, :], x[:, None])
    weights = nuisance(mass.ravel(), star.ravel(), None, law.prior).reshape(mass.shape)
    if law.family == "period":
        period = 365.25 * law.centre ** 1.5
    else:
        peak = law.centre * star ** SLOPES[law.family]
        period = 365.25 * np.sqrt(peak ** 3 / (star + mass / MJ))
    s = 1.5 * np.log(10.0) * law.width
    gaussian = (
        s
        * np.sqrt(2 * np.pi)
        * (ndtr(np.log(8000.0 / period) / s) - ndtr(np.log(100.0 / period) / s))
    )
    peak = area / 2 * ((weights * gaussian) @ q)
    return peak if np.isinf(law.strength) else LOG_P * area + law.strength * peak


def by_host(x, twins, noise):
    """Return probabilities per simulated host for the three competing outcomes."""
    d = x[x.noise == noise].copy()
    z = twins[twins.noise == noise].copy()
    h = (
        d[["star", "host_msun", "stratum", "weight"]]
        .drop_duplicates()
        .set_index("star")
        .sort_index()
    )
    require(h.index.is_unique and len(h) == N_PER_CELL * PARTS, "Incomplete survey frame")
    ix = h.index.get_indexer(d.star)
    it = h.index.get_indexer(z.star)
    n = d.block.nunique()
    require(z.block.nunique() == n and (it >= 0).all(), "Twin and planet hosts differ")
    # Remove the parent weights applied by volume_power. Each stratum is combined separately.
    d["area"] = d.area / d.weight
    h["p0"] = (np.bincount(ix, d.control) + np.bincount(it, z.control)) / (n * 28)
    h["pt"] = np.bincount(it, z.selected * z.area / z.weight) / (n * LOG_P)
    response = Response(d, PARTS)
    contributions = []
    for name in CASES:
        law = LAW[name]
        total = normalization(h.host_msun.to_numpy(), law)
        w = response.weight(law) / total[ix] / n
        success = w * d.selected.to_numpy()
        h[name] = np.bincount(ix, success)
        h[name + "_integral"] = np.bincount(ix, w)
        # Relative weights for a class of apparent companions. Use true mass for the class.
        period_bin = np.searchsorted(PERIOD_EDGES, d.period_days.to_numpy(), side="right")
        for j, group in enumerate(GROUPS):
            mask = d.group.eq(group)
            for m, lo, hi in [("2-5", 2.0, 5.0), ("5-20", 5.0, 20.0), ("20-50", 20.0, 50.0)]:
                k = mask & d.true_mj.ge(lo) & d.true_mj.lt(hi)
                y = np.bincount(period_bin[k], (success * d.weight.to_numpy())[k], minlength=NBIN)
                contributions.append(
                    dict(
                        noise=noise,
                        law=name,
                        group=group,
                        true_mass=m,
                        selected_weight=y.sum(),
                        **{"p%d" % i: v for i, v in enumerate(y)}
                    )
                )
    return h, contributions


def maximize(k, n, b, s, t, u):
    """Concave binomial likelihood. Vectorized across replicates, last axis is the set of cells."""
    k, n, b, s, t = np.broadcast_arrays(k, n, b, s, t)
    require(0 <= u < 1 and np.all((k >= 0) & (n >= k)), "Invalid census")
    intercept = b * (1 - u) + u * t
    slope = s - b
    require(
        np.all((intercept >= 0) & (intercept < 1)) and np.all((s >= 0) & (s <= 1)),
        "Invalid probability",
    )

    def score(value):
        q = np.clip(intercept + slope * value[..., None], 1.0e-16, 1.0 - 1.0e-16)
        return np.sum(slope * (k - n * q) / (q * (1.0 - q)), axis=-1)

    low = np.zeros(k.shape[:-1])
    high = np.full_like(low, 1.0 - u)
    at_zero, at_top = score(low) <= 0, score(high) >= 0
    for _ in range(40):
        middle = (low + high) * 0.5
        left = score(middle) > 0
        low, high = np.where(left, middle, low), np.where(left, high, middle)
    return np.where(at_zero, 0.0, np.where(at_top, 1.0 - u, (low + high) * 0.5))


def deviance(k, n, q):
    """Binomial deviance contributions, including the stars that did not meet the fitted cuts."""
    k, n, q = np.broadcast_arrays(k, n, q)
    require(np.all((q >= 0) & (q <= 1)), "Invalid count prediction")
    return 2.0 * (xlogy(k, k / n) - xlogy(k, q) + xlogy(n - k, (n - k) / n) - xlogy(n - k, 1 - q))


def boot(h, rep):
    cols = ["p0", "pt", *CASES]
    values = np.empty((rep + 1, PARTS, len(cols)))
    for cell, g in h.groupby("stratum"):
        a = g[cols].to_numpy()
        require(len(a) == N_PER_CELL, "Wrong bootstrap cell")
        rng = np.random.default_rng([311249, cell])
        z = rng.multinomial(len(a), np.full(len(a), 1.0 / len(a)), size=rep)
        values[0, cell] = a.mean(axis=0)
        values[1:, cell] = z @ a / len(a)
    return values


def predicted(f, b, s, t, u):
    return (1.0 - u) * b + u * t + np.asarray(f)[..., None] * (s - b)


def compare(noise, parent, h, rep):
    frame = (
        parent[parent.eligible]
        .groupby("stratum")
        .agg(n=("selected", "size"), k=("selected", "sum"))
        .sort_index()
    )
    n = frame.n.to_numpy().reshape(3, 4)
    count = frame.k.to_numpy().reshape(3, 4)
    np.testing.assert_allclose(n.ravel(), h.groupby("stratum").weight.sum())
    rng = np.random.default_rng(311247)
    draws = rng.beta(count + 0.5, n - count + 0.5, size=(rep, 3, 4))
    k = np.concatenate([count[None, :, :], n * draws], axis=0)
    rates = boot(h, rep).reshape(rep + 1, 3, 4, -1)
    totals, cells, test = [], [], []
    held = np.arange(4)
    t = rates[:, :, :, 1]
    for i, name in enumerate(CASES):
        s = rates[:, :, :, 2 + i]
        for case, use, u in BACKGROUND:
            b = rates[:, :, :, 0] * use
            f = maximize(k, n, b, s, t, u)
            probability = predicted(f, b, s, t, u)
            floor = predicted(np.zeros_like(f), b, s, t, u)
            q = probability[0]
            dev = deviance(count, n, q)
            for j, group in enumerate(GROUPS):
                keys = dict(noise=noise, law=name, assumption=case, group=group)
                row = dict(
                    **keys,
                    n=n[j].sum(),
                    selected=count[j].sum(),
                    u=u,
                    rate=count[j].sum() / n[j].sum(),
                    background=(n[j] * floor[0, j]).sum(),
                    predicted=(n[j] * q[j]).sum(),
                    p0=np.average(b[0, j], weights=n[j]),
                    pt=np.average(t[0, j], weights=n[j]),
                    ps=np.average(s[0, j], weights=n[j]),
                    f=f[0, j],
                    deviance=dev[j].sum(),
                    replicates=rep,
                    zero_share=np.mean(f[1:, j] == 0.0),
                    saturated_share=np.mean(f[1:, j] == 1.0 - u)
                )
                for label, y in [
                    ("f", f[1:, j]),
                    ("ps", (s[1:, j] @ n[j]) / n[j].sum()),
                    ("floor", floor[1:, j] @ n[j]),
                ]:
                    row[label + "_lo"], row[label + "_median"], row[label + "_hi"] = np.percentile(
                        y, [2.5, 50.0, 97.5]
                    )
                totals.append(row)
                for l in held:
                    cells.append(
                        dict(
                            **keys,
                            stratum=4 * j + l,
                            n=n[j, l],
                            k=count[j, l],
                            p0=b[0, j, l],
                            ps=s[0, j, l],
                            pt=t[0, j, l],
                            predict=q[j, l] * n[j, l],
                            floor=floor[0, j, l] * n[j, l],
                            deviance=dev[j, l]
                        )
                    )
            for axis, fold in (("sky", held % 2), ("distance", held // 2)):
                for value in (0, 1):
                    mask = fold == value
                    tr = ~mask
                    f_train = maximize(
                        count[:, tr], n[:, tr], b[0][:, tr], s[0][:, tr], t[0][:, tr], u
                    )
                    p_test = predicted(f_train, b[0][:, mask], s[0][:, mask], t[0][:, mask], u)
                    d = deviance(count[:, mask], n[:, mask], p_test)
                    for j, group in enumerate(GROUPS):
                        test.append(
                            dict(
                                noise=noise,
                                law=name,
                                assumption=case,
                                group=group,
                                axis=axis,
                                withheld=value,
                                f_training=f_train[j],
                                n=n[j, mask].sum(),
                                k=count[j, mask].sum(),
                                predict=(p_test[j] * n[j, mask]).sum(),
                                deviance=d[j].sum(),
                            )
                        )
    return totals, cells, test


def transition(x):
    # Every true interval contributes misses, warning failures, mass failures, five fitted bands.
    from audit import BANDS

    results = []
    for (noise, group), d in x.groupby(["noise", "group"]):
        for label, lo, hi in [("2-5", 2.0, 5.0), ("5-20", 5.0, 20.0), ("20-50", 20.0, 50.0)]:
            use = d.true_mj.ge(lo) & d.true_mj.lt(hi)
            for source in BANDS:
                a = d[use & d.true_band.eq(source)]
                if a.empty:
                    continue
                w = a.area.to_numpy()
                outcomes = [
                    ("missed", ~a.admitted),
                    ("warning", a.bits.gt(0)),
                    ("below5", a.bits.eq(0) & a.fit_mj.lt(5.0)),
                    ("above20", a.bits.eq(0) & a.fit_mj.ge(20.0)),
                ]
                outcomes.extend((name, a.selected & a.fit_band.eq(name)) for name in BANDS)
                row = dict(
                    noise=noise,
                    group=group,
                    true_mass=label,
                    true_band=source,
                    trials=len(a),
                    hosts=a.star.nunique(),
                    area=w.sum(),
                    selected=a.selected.sum(),
                    p_selected=np.average(a.selected, weights=w),
                )
                for name, y in outcomes:
                    row[name] = y.sum()
                    row[name + "_rate"] = np.average(y, weights=w)
                require(
                    sum(row[name] for name, _ in outcomes) == len(a), "Unclassified survey orbit"
                )
                results.append(row)
    return results


def run(folder, dest, rep):
    a = sample_frame(folder)[0]
    x = trials(folder)
    twins = trials(folder, "twins")
    write(transition(x), "volume_transfer", dest)
    tables = [[], [], [], []]
    stars = []
    for noise in ("synthetic", "residual"):
        h, parts = by_host(x, twins, noise)
        stars.append(h.assign(noise=noise))
        for record, rows in zip(tables, (*compare(noise, a, h, rep), parts)):
            record.extend(rows)
    write(pd.concat(stars).reset_index(), "volume_response", dest)
    for name, rows in zip(("normalization", "cells", "holdouts", "true_mass"), tables):
        write(rows, "volume_" + name, dest)
    q = pd.DataFrame(tables[0])
    print(
        q[q.law.eq("flat")][
            [
                "noise",
                "assumption",
                "group",
                "selected",
                "background",
                "f",
                "f_lo",
                "f_hi",
                "deviance",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--rep", type=int, default=4096)
    a = p.parse_args()
    run(a.folder, a.out, a.rep)
