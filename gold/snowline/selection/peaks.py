"""Forward predictions and the original high-to-low period-mode diagnostic."""
import argparse
from pathlib import Path

import numpy as np
from scipy.fft import rfft, irfft
from scipy.ndimage import gaussian_filter1d

from audit import OUTPUT, write, require, observed, COUNTS, GROUPS, P0
from model import Response, selected, observed_counts, LAW
from power import EXPERIMENTS, PRIMARY

BW = 0.1125
STEP = 0.005
BIAS = 0.65
SIZE = 1152
CENTER = 0.075
TRUTHS = (
    "flat",
    "rising",
    "period_1400_x2",
    "period_1400_x5",
    "radius_x2",
    "linear_x2",
    "linear_x5",
    "linear_peak_only",
    "quadratic_x5",
    "flat_joint",
    "linear_x2_joint",
)
EXTRA = (
    "falling",
    "turnover",
    "period_nominal_x2",
    "linear_x1.5",
    "linear_x3",
    "linear_x9",
    "period_peak_only",
    "radius_peak_only",
    "flat_knee",
    "linear_x2_knee",
    "flat_e",
    "linear_x2_e",
)
DESIGNS = (
    "target_matched",
    "target_pooled",
    "target_keep4",
    "field_synthetic",
    "hip_synthetic",
    "hip_residual",
    "twins",
    "target_residual",
    "field_residual",
    "target_bias",
)
DELTA = np.minimum(np.arange(SIZE), SIZE - np.arange(SIZE)) * STEP
KERNEL = rfft(np.exp(-0.5 * (DELTA / BW) ** 2))


def density(days, weight):
    """Expected log-period KDE, evaluated on a 0.001-dex grid using a 6-sigma kernel."""
    i = np.rint((np.log10(days) + 0.75) * 1000).astype(int)
    h = np.bincount(i, weights=weight, minlength=5601)
    d = gaussian_filter1d(h / h.sum(), BW * 1000.0, mode="constant", truncate=6.0) * 1000.0
    p = 10 ** (np.arange(len(h)) / 1000.0 - 0.75)
    return p, d


def multiple_modes(x, weights=None):
    """Fast KDE via circular convolution with >5 Gaussian widths of zero padding."""
    logp = np.log10(x)
    require(logp.min() > -0.001 and logp.max() < 4.40, "KDE support exceeded")
    j = np.rint((logp + BIAS) / STEP).astype(int)
    k = j + np.arange(len(j))[:, None] * SIZE
    w = None if weights is None else np.asarray(weights, dtype=float).ravel()
    b = np.bincount(k.ravel(), weights=w, minlength=len(j) * SIZE).reshape(-1, SIZE)
    require((b.sum(axis=1) > 0).all(), "Empty period histogram")
    y = irfft(rfft(b, axis=1) * KERNEL, n=SIZE, axis=1)
    i = np.arange(len(b))
    m = y.argmax(axis=1)
    y1, y2, y3 = y[i, m - 1], y[i, m], y[i, m + 1]
    delta = 0.5 * (y1 - y3) / (y1 - 2 * y2 + y3)
    return 10 ** ((m + delta) * STEP - BIAS)


def bands(x):
    from_snow = x.fit_band.eq("centre").to_numpy(dtype=int)
    from_fixed = (
        ((2.0 / 3.0) * np.log10(x.period_days / P0))
        .between(-CENTER, CENTER, inclusive="left")
        .to_numpy(dtype=int)
    )
    return from_snow, from_fixed


def observations():
    a = observed().rename(columns={"days": "period_days", "mass_mj": "fit_mj"})
    med = []
    for group in GROUPS:
        u = a.loc[a.group.eq(group), "period_days"].to_numpy()
        med.append(multiple_modes(u[None, :])[0])
    ratio = med[-1] / med[0]
    require(abs(ratio - 1.026) < 0.005, "Mode calculation changed")
    q, v = bands(a)
    require((q.sum(), v.sum()) == (256, 258), "Band assignments changed")
    return ratio


def replicate(d, w, N, rng, rep, counts=COUNTS):
    """Mock detected surveys conditional on the recorded counts in each stratum."""
    sel = d.stratum.to_numpy()
    p = d.period_days.to_numpy()
    mass = d.host_msun.to_numpy()
    out = d.fit_band.eq("outer").to_numpy()
    c1, c2 = bands(d)
    idx = [np.flatnonzero(sel == s) for s in range(len(N))]
    probs = [w[j] / w[j].sum() for j in idx]
    result = []
    for start in range(0, rep, 192):
        n = min(rep - start, 192)
        draws = np.hstack([rng.choice(j, size=(n, num), p=q) for j, num, q in zip(idx, N, probs)])
        # Strata always sort first by stellar mass, then by sensitivity.
        low = draws[:, : counts[0]]
        high = draws[:, -counts[2] :]
        require((mass[low] < 0.8).all() and (mass[high] >= 1).all(), "Wrong simulated groups")
        ratio = multiple_modes(p[high]) / multiple_modes(p[low])
        result.append(
            np.column_stack(
                [ratio, c1[draws].sum(axis=1), c2[draws].sum(axis=1), out[high].sum(axis=1)]
            )
        )
    return np.vstack(result)


def single(tag, d, law, sizes, rep, seed, obsratio, curves, counts=COUNTS, observed_centre=256):
    response = Response(d, len(sizes))
    w = response.weight(law)
    group = d.group.to_numpy()
    a, b = bands(d)
    q = np.bincount(response.group, w)
    weight = w * sizes[response.group] / q[response.group]
    rows = []
    modes = []
    # Expected frequencies for an ensemble with the same observed stratum counts.
    pzero = 1.0
    for g in GROUPS:
        m = group == g
        p, z = density(response.fitted[m], weight[m])
        modes.append(p[z.argmax()])
        outer = d.fit_band.eq("outer").to_numpy()
        if g == "high":
            for st in np.unique(response.group[m]):
                f = response.group == st
                pr = np.average(outer[f], weights=w[f])
                pzero *= (1.0 - pr) ** int(sizes[st])
        if tag == PRIMARY and law.name in (
            "flat",
            "linear_x2",
            "linear_x5",
            "period_1400_x2",
            "linear_peak_only",
        ):
            vals = (p >= 150) & (p <= 5200) & (np.arange(len(p)) % 5 == 0)
            curves.extend(
                dict(truth=law.name, group=g, days=x, density=v) for x, v in zip(p[vals], z[vals])
            )
        rows.append(
            dict(
                experiment=tag,
                truth=law.name,
                group=g,
                draws=int(m.sum()),
                stars=d.star[m].nunique(),
                cadences=d.donor_id[m].nunique(),
                mode=modes[-1],
                mean_counts=weight[m].sum(),
                effective=weight[m].sum() ** 2 / np.sum(weight[m] ** 2),
                centre=np.sum(weight[m] * a[m]),
                period_centre=np.sum(weight[m] * b[m]),
                outer=np.sum(weight[m] * outer[m]),
                accurate_fraction=np.average(d.err[m] <= 0.05, weights=weight[m]),
            )
        )
    s = replicate(d, w, sizes, np.random.default_rng(seed), rep, counts)
    r = dict(
        experiment=tag,
        truth=law.name,
        replicates=rep,
        ratio=modes[-1] / modes[0],
        p_ratio_le_observed=np.mean(s[:, 0] <= obsratio),
        p_linear_more=np.mean(s[:, 1] > s[:, 2]),
        p_centre_ge_observed=np.mean(s[:, 1] >= observed_centre),
        p_no_high_outer=pzero,
        observed_ratio_approx=obsratio,
        mean_linear=np.dot(weight, a),
        mean_fixed=np.dot(weight, b),
    )
    for key, arr in [
        ("ratio", s[:, 0]),
        ("centre", s[:, 1]),
        ("period_centre", s[:, 2]),
        ("high_outer", s[:, 3]),
    ]:
        for label, value in zip(["lo", "median", "hi"], np.quantile(arr, [0.025, 0.5, 0.975])):
            r[key + "_" + label] = value
    return rows, r


def run(tags, dest, rep):
    table = []
    freq = []
    curves = []
    actual = observations()
    for tag in tags:
        if tag == "twins":
            profile, noise, cut, split = "twins", "synthetic", "zero", False
            laws = ["flat"]
        else:
            profile, noise, cut, split, _, _ = EXPERIMENTS[tag]
            laws = TRUTHS + (EXTRA if tag == PRIMARY else ())
        d = selected(profile, noise, cut, split)
        sizes = observed_counts(split).sum(axis=1)
        for i, name in enumerate(laws):
            seed = [6302312, DESIGNS.index(tag), i]
            rows, stats = single(tag, d, LAW[name], sizes, rep, seed, actual, curves)
            table.extend(rows)
            freq.append(stats)
        print(tag, len(d), "selected,", len(laws), "laws", flush=True)
    write(table, "peak_predictions", dest)
    write(freq, "peak_recovery", dest)
    if curves:
        write(curves, "peak_curves", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--experiments", nargs="+", default=DESIGNS, choices=DESIGNS)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    args = p.parse_args()
    run(args.experiments, args.out, args.rep)
