"""Construct independent local baseline and correlated-noise blocks, BTJD and ppm."""

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

root = Path(__file__).resolve().parent
out = root / "results"
targets = {"A": "63082902", "B": "52869343"}
eph = {"A": (10.2985747, 3271.875553, 2.0), "B": (16.618589, 3679.654413, 3.35)}
sky = {"A": (117.99048135276, 18.1263764157), "B": (102.07364220091, -33.0178582868)}


def mad(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def sector_data(star):
    df = pd.read_csv(root / "inputs" / f"{star}.csv.gz")
    p, tc, _h = eph[star]
    for sc, d in df.groupby("sector"):
        t = d.t.values
        dt = float(np.median(d.texp))
        f = d.flux.values
        assert np.all(np.diff(t) > 0)

        def med(y, step=dt):
            return y.rolling(round(0.45 / step), center=True, min_periods=4).median()

        keep = np.hypot(d.cx - med(d.cx), d.cy - med(d.cy)).values < 0.05
        if star == "A":
            keep &= abs(t - 2561.2739) > 0.25
        smooth = (
            pd.Series(f)
            .rolling(max(int(0.16 / dt), 7), center=True, min_periods=2)
            .median()
            .values
        )
        keep &= abs(f - smooth) < 7.5 * mad(np.diff(f)) / np.sqrt(2)
        x = t[keep]
        y = (f[keep] - 1) * 1e6
        k = max(1, round(600 / (86400 * dt)))
        q = np.r_[0, 1 + np.where(np.diff(x) > dt * 1.45)[0], len(x)]
        bins = np.concatenate([np.arange(a, b, k) for a, b in itertools.pairwise(q)])
        n = np.diff(np.r_[bins, len(x)])
        t1 = np.add.reduceat(x, bins) / n
        f1 = np.add.reduceat(y, bins) / n
        w = n * dt
        full = n == k
        ok = full.copy()
        for c in [tc, 3266.8142] if star == "A" else [tc, tc + p / 2]:
            ok &= abs((t1 - c + p / 2) % p - p / 2) > 0.13
        # Variogram for real out-of-event points. Fit an OU component at a fixed 50 min timescale.
        tau = 50 / 1440
        v = []
        X = []
        for lag in range(1, max(4, int(0.095 / (k * dt))) + 1):
            sel = (
                ok[lag:]
                & ok[:-lag]
                & (
                    np.diff(np.c_[t1[:-lag], t1[lag:]], axis=1)[:, 0]
                    < dt * k * (lag + 0.7)
                )
            )
            if sel.sum() > 30:
                v.append(0.5 * mad((f1[lag:] - f1[:-lag])[sel]) ** 2)
                X.append([1, 1 - np.exp(-lag * k * dt / tau)])
        from scipy.optimize import nnls

        vwhite, vred = nnls(np.array(X), np.array(v))[0]
        white = max(np.sqrt(vwhite), 0.85 * np.sqrt(v[0]))
        red = max(np.sqrt(vred), 0.05 * white)
        yield (
            int(sc),
            t1,
            f1,
            w,
            white * np.sqrt(k / n),
            red,
            tau,
            d.dilution.median(),
            len(t),
            int(keep.sum()),
        )


def extract(star, redscale=1.0, base_hours=None):
    # One local linear continuum per cycle. All selected data remain fixed during sampling.
    p, tc, h = eph[star]
    rec = []
    data = []
    diag = []
    for sc, t, f, w, s, r, tau, dil, n, nkeep in sector_data(star):
        diag.append(
            [star, sc, n, nkeep, len(t), np.median(s), r, dil, t.min(), t.max()]
        )
        for side, c0 in enumerate([tc, 3266.8142 if star == "A" else tc + p / 2]):
            width = (base_hours or (7 if star == "A" else 9)) / 24
            for cycle in np.unique(np.rint((t - c0) / p).astype(int)):
                center = c0 + p * cycle
                i = abs(t - center) < width
                if not i.any():
                    continue
                x = t[i] - center
                y = f[i]
                a = w[i]
                mask = (
                    abs(x) < (h if not side else (2.62 if star == "A" else 3.35)) / 48
                )
                cut = (h if not side else (2.62 if star == "A" else 3.35)) * 0.65 / 24
                left = (x < -cut).sum()
                right = (x > cut).sum()
                usable = min(left, right) >= 3 and mask.sum() >= 3
                rec.append(
                    [
                        star,
                        sc,
                        side,
                        cycle,
                        center,
                        len(y),
                        left,
                        right,
                        mask.sum(),
                        usable,
                    ]
                )
                if not usable:
                    continue
                C = np.diag(s[i] ** 2) + (r * redscale) ** 2 * np.exp(
                    -abs(x[:, None] - x) / tau
                )
                W = cho_solve(cho_factor(C), np.eye(len(x)))
                L = np.c_[np.ones(len(x)), x]
                H = W @ L
                W -= H @ np.linalg.solve(L.T @ H, H.T)
                assert abs(W @ L).max() < 1e-8
                data.append(
                    {
                        "star": star,
                        "sc": sc,
                        "side": side,
                        "cycle": cycle,
                        "center": center,
                        "t": x,
                        "w": a,
                        "y": y,
                        "W": W,
                        "dil": dil,
                    }
                )
    return data, diag, rec


def blocks(star, **kw):
    data, _diag, _rec = extract(star, **kw)
    lst = []
    for d in data:
        n = len(d["t"])
        if star == "B" and d["side"]:
            continue
        assert n < 512 and d["w"].max() < 0.024
        lst.extend(
            (
                [n, d["side"], d["cycle"], d["center"], d["dil"]],
                d["t"],
                d["w"],
                d["W"] @ d["y"],
                d["W"].ravel(),
            )
        )
    return np.r_[np.concatenate(lst), 0.0]


if __name__ == "__main__":
    d = []
    e = []
    for st in "AB":
        dat, di, ee = extract(st)
        d += di
        e += ee
    tab = pd.DataFrame(
        d,
        columns=[
            "star",
            "sector",
            "n_all",
            "kept",
            "bins",
            "white_ppm",
            "red_ppm",
            "dilution",
            "start",
            "end",
        ],
    )
    tab.to_csv(out / "sectors.csv", index=False)
    print(tab.round(3).to_string(index=False))
    tab = pd.DataFrame(
        e,
        columns=[
            "star",
            "sector",
            "side",
            "cycle",
            "center",
            "n",
            "left",
            "right",
            "on",
            "usable",
        ],
    )
    tab.to_csv(out / "windows.csv", index=False)
    print(tab.groupby(["star", "side"]).usable.sum())
    print(tab[~tab.usable].to_string(index=False))
