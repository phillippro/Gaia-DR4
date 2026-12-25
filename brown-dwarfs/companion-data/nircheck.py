"""Pairwise spectral registration diagnostic. No new RV adopted by this step.

Use a weighted correlation of masked and telluric-divided spectra. Check
whether the lag has a unique peak and is reproduced by other orders. The
control is a separate brown dwarf observed with an independent setup.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

from atmosphere import C, gfilter
from inventory import read, save
from nirspec import SRC


def stack(arr, vmin, vmax, cut, step):
    # Use 2 km/s samples (roughly half the detector dispersion) for the
    # NIRSPEC products. Each exposure is already in a barycentric log grid.
    grid = np.arange(vmin, vmax, step)
    W = np.zeros(len(grid))
    F = W.copy()
    for x, a, e, m, T, der in arr:
        mask = m & (T > cut) & (abs(der) < 0.035) & (a > -0.3) & (a < 1.8)
        err = np.hypot(e, 0.015 + 0.24 * abs(1.0 - T))
        weight = mask * (T / err) ** 2
        z = np.where(mask, a / np.maximum(T, 0.25), 0.0)
        lerp = lambda t: np.interp(grid, x, t, left=0.0, right=0.0)
        F += lerp(z * weight)
        W += lerp(weight)
    sm = lambda x: gfilter(x, 90.0 / step)
    avg = sm(F) / np.maximum(1.0e-6, sm(W))
    smooth = lambda x: gfilter(x, 4.0 / step)
    base = smooth(W)
    flux = smooth(F) / np.maximum(1.0e-7, base) - avg
    ok = (base > 0.2 * np.percentile(base, 75)) & (avg > 0.35) & (avg < 1.8) & (W > 1)
    w = base * ok
    return flux, w


def corr(a, b, lags):
    # A positive lag is redder on the second date.
    fa, wa = a
    fb, wb = b

    def one(k):
        if k < 0:
            t = slice(-k, None)
            u = slice(None, k)
        elif k > 0:
            t = slice(None, -k)
            u = slice(k, None)
        else:
            t = u = slice(None)
        w1, w2 = wa[t], wb[u]
        weight = w1 * w2 / np.maximum(w1 + w2, 0.01)
        x, y = fa[t], fb[u]
        return np.array(
            [(x * y) @ weight, (x * x) @ weight, (y * y) @ weight, np.count_nonzero(weight)]
        )

    return np.stack([one(k) for k in lags])


def describe(z, lags, step):
    c = z[:, 0] / np.sqrt(np.maximum(1.0e-12, z[:, 1] * z[:, 2]))
    v = lags * step
    j = np.argmax(c)
    lag = v[j]
    if 0 < j < len(v) - 1:
        p, q, r = c[j - 1 : j + 2]
        lag += 0.5 * step * (p - r) / (p - 2 * q + r)
    outside = abs(v - lag) >= 25.0
    return dict(
        shift_kms=lag,
        corr=c[j],
        n_overlap=z[j, 3],
        second=c[outside].max(),
        offpeak_std=np.std(c[outside]),
        peak_gap=c[j] - c[outside].max(),
        zero_corr=c[len(v) // 2],
    )


def matches(data, ref=None, step=2.0, cuts=(0.8, 0.9, 0.95), minimum=1):
    rows = []
    all_dates = sorted({k[0] for k in data})
    orders = sorted({k[1] for k in data})
    lags = np.arange(-int(90 / step), int(90 / step) + 1)
    for cut in cuts:
        coadd = {}
        for m in orders:
            obs = [it for (dt, n), v in data.items() if n == m for it in v]
            lo = min(r[0][0] for r in obs)
            hi = max(r[0][-1] for r in obs)
            for dt in all_dates:
                if len(data.get((dt, m), [])) >= minimum:
                    coadd[dt, m] = stack(data[dt, m], lo, hi, cut, step)
        for a, b in combinations(all_dates, 2):
            joint = []
            used = []
            for m in orders + ["pooled"]:
                if m == "pooled":
                    if not joint:
                        continue
                    series = np.sum(joint, axis=0)
                else:
                    if (a, m) not in coadd or (b, m) not in coadd:
                        continue
                    series = corr(coadd[a, m], coadd[b, m], lags)
                    if np.min(series[:, 3]) < 200:
                        continue
                    joint.append(series)
                    used.append(m)
                r = describe(series, lags, step)
                rr = dict(
                    date1=a,
                    date2=b,
                    transmission_min=cut,
                    order=m,
                    orders="|".join(map(str, used)) if m == "pooled" else str(m),
                    n1=len(data.get((a, m), [])) if m != "pooled" else "",
                    n2=len(data.get((b, m), [])) if m != "pooled" else "",
                    **r
                )
                if ref is not None:
                    rr.update(
                        published_difference=ref[b] - ref[a],
                        residual=r["shift_kms"] - ref[b] + ref[a],
                    )
                rows.append(rr)
    return rows


def main():
    report = []
    ref = {r["date"].replace("-", ""): float(r["rv_kms"]) for r in read("results/rv1510.csv")}
    for name, sid in SRC.items():
        data = defaultdict(list)
        for r in read("results/nirspec_orders.csv"):
            if r["source_id"] != sid or r["status"] != "registered":
                continue
            with np.load(Path("scratch/kcal") / (Path(r["path"]).stem + ".npz")) as f:
                x = C * np.log(f["w"]) + C * np.log1p(float(r["bary_kms"]) / C)
                data[(r["date"], int(r["order"]))].append(
                    (x, f["flux"], f["err"], f["ok"], f["T"], f["deriv"])
                )
        for r in matches(data, ref if name == "1510" else None, minimum=1 if name == "1510" else 2):
            report.append(dict(source_id=sid, **r))
    save("results/nirspec_check.csv", report)


if __name__ == "__main__":
    main()
