"""Independent phase-curve checks. Timing conditioned on solutions unless stated."""

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp

from transit import eph, extract, mad, out, sector_data


def coh(st, db):
    p, c, occ = db[["P", "tc", "occ"]].median()
    L = []
    g = []
    for sc, t, y, w, err, r, tau, dil, n, m in sector_data(st):
        v = (abs((t - c + 0.5 * p) % p - 0.5 * p) > 0.15) & (
            abs((t - occ + 0.5 * p) % p - 0.5 * p) > (0.15 if st == "A" else 0.32)
        )
        # Hourly bins for rotation diagnostics. Remove linear drifts independently.
        x = t[v]
        z = y[v]
        a = pd.DataFrame({"t": x, "y": z}).groupby(np.floor(x * 24)).median()
        x = a.t.values
        z = a.y.values
        z -= np.polyval(np.polyfit(x - x.mean(), z, 1), x - x.mean())
        top = 0.8 * (x.max() - x.min())
        freq = np.arange(1.0 / top, 5, 1 / (20 * (x.max() - x.min())))
        ls = LombScargle(x, z)
        power = ls.power(freq)
        i = power.argmax()
        L.append(
            [
                st,
                sc,
                len(x),
                mad(z),
                1.0 / freq[i],
                power[i],
                ls.power(1 / p),
                ls.power(2 / p),
            ]
        )
        g.append(np.c_[x, z, np.full(len(z), sc)])
    return L, np.vstack(g)


def flare_check(st, db):
    # Fixed recurrent profile, compare symmetric chord and fast-rise exponential tail.
    d = extract(st)[0]
    z = [q for q in d if q["side"] == 0]
    p, t, b, dur, u = db[["P", "tc", "b", "D_h", "u"]].median()
    rows = []
    for q in z:
        center = t + q["cycle"] * p
        xx = (q["t"] + q["center"] - center) * 24
        x = xx[:, None] + q["w"][:, None] * 24 * (np.arange(21) / 21 - 0.5 + 0.5 / 21)
        w = q["W"]
        y = q["y"]
        a = q["dil"]
        arg = (2 * x / dur) ** 2
        term = (
            (arg <= 1)
            * (1 - u + u * np.sqrt(np.maximum(0, (1 - b * b) * (1 - arg))))
            / (1 - u + u * np.sqrt(1 - b * b))
        )
        X = a * term.mean(1)
        S = X @ w @ X
        D = X @ w @ y
        l = a * (term * (x < 0)).mean(1)
        Y = np.c_[l, X - l]
        M = Y.T @ w @ Y
        v = Y.T @ w @ y
        rows.append(
            [st, q["sc"], int(q["cycle"]), D / S, 1 / np.sqrt(S), D, S, *M.ravel(), *v]
        )
    r = pd.DataFrame(
        rows,
        columns=[
            "star",
            "sector",
            "cycle",
            "peak",
            "err",
            "D",
            "H",
            "M00",
            "M01",
            "M10",
            "M11",
            "v0",
            "v1",
        ],
    )
    z0 = r.D.sum() / np.sqrt(r.H.sum())
    sn = [
        tr.D.sum() / np.sqrt(tr.H.sum())
        for sc in r.sector.unique()
        for tr in [r[r.sector != sc]]
    ]
    m = r.sum(numeric_only=True)
    V = np.linalg.inv(m[["M00", "M01", "M10", "M11"]].to_numpy().reshape(2, 2))
    w = np.array([1, -1])
    diff = w @ V @ m[["v0", "v1"]].to_numpy()
    # Allow common flare onset to move, scan decay time and repeat phase.
    dd = []
    hh = []
    offset, tau = np.meshgrid(
        np.linspace(-dur, 0.5 * dur, 45), np.geomspace(0.12, 3.2, 16)
    )
    offset = offset.ravel()
    tau = tau.ravel()
    for q in z:
        xx = (q["t"] + q["center"] - (t + q["cycle"] * p)) * 24
        X = np.zeros((len(xx), len(tau)))
        for t0 in np.linspace(-0.45, 0.45, 10):
            x = xx[:, None] + t0 * q["w"][:, None] * 24 - offset
            X += np.exp(-np.maximum(0, x) / tau - np.maximum(0, -x) / (0.15 * tau)) / 10
        X *= q["dil"]
        dd.append((q["W"] @ q["y"]) @ X)
        hh.append((X * (q["W"] @ X)).sum(0))
    zz = np.sum(dd, 0) / np.sqrt(np.sum(hh, 0))
    i = np.argmax(zz)
    res = {
        "star": st,
        "n": len(r),
        "positive": (r.peak > 0).sum(),
        "peak": r.D.sum() / r.H.sum(),
        "err": r.H.sum() ** -0.5,
        "z": z0,
        "loo_min": min(sn),
        "loo_max": max(sn),
        "left_right_ppm": diff,
        "left_right_err": np.sqrt(w @ V @ w),
        "flare_max_z": zz[i],
        "flare_offset_h": offset[i],
        "flare_decay_h": tau[i],
        "delta_chi2": z0**2 - zz[i] ** 2,
    }
    return r, res


def eclipseB(db):
    # Marginalize timing for a possible secondary eclipse. Only observations with
    # both flanks, out to ±0.7 day, are used. Quadratic trend + sector noise.
    s = "B"
    p, c, _h = eph[s]
    c += p / 2
    n = len(db)
    H = np.zeros(n)
    D = np.zeros(n)
    hit = 0
    for sc, t, y, w, err, r, tau, dil, _, _ in sector_data(s):
        for j in np.unique(np.rint((t - c) / p).astype(int)):
            mid = c + j * p
            v = abs(t - mid) < 0.70
            x = t[v] - mid
            if (x < -0.35).sum() < 5 or (x > 0.35).sum() < 5:
                continue
            L = np.c_[np.ones(len(x)), x, x * x]
            C = np.diag(err[v] ** 2) + r * r * np.exp(-abs(x[:, None] - x) / tau)
            W = cho_solve(cho_factor(C), np.eye(len(x)))
            U = W @ L
            W -= U @ np.linalg.solve(L.T @ U, U.T)
            shift = db.occ.values + db.P.values * j - mid
            dt = db.D_occ_h.values / 48
            Z = -dil * np.clip((dt - abs(x[:, None] - shift)) / w[v, None] + 0.5, 0, 1)
            D += Z.T @ (W @ y[v])
            H += (Z * (W @ Z)).sum(0)
            hit += 1
    depth = np.arange(0.0, 5001.0, 5)
    ll = depth[:, None] * D[None, :] - 0.5 * depth[:, None] ** 2 * H[None, :]
    pr = np.exp(logsumexp(ll, axis=1) - np.log(n))
    cum = pr.cumsum() / pr.sum()
    pd.DataFrame({"depth_ppm": depth, "mean_likelihood_ratio": pr, "cdf": cum}).to_csv(
        out / "secondary_B.csv", index=False
    )
    return {
        "n_occ": hit,
        "max_likelihood_ppm": depth[pr.argmax()],
        "upper95_ppm": np.interp(0.95, cum, depth),
        "tail_ratio": pr[-1],
        "min_period_coverage": (H > 0).mean(),
    }


if __name__ == "__main__":
    a = []
    l = []
    r = []
    for s in "AB":
        db = pd.read_csv(out / f"posterior_{s}1.csv.gz")
        q, b = coh(s, db)
        l += q
        df, z = flare_check(s, db)
        if s == "B":
            z.update(eclipseB(db))
        a.append(z)
        r.append(df)
        print(z)
    pd.DataFrame(a).to_csv(out / "activity.csv", index=False)
    pd.concat(r).to_csv(out / "event_profile.csv", index=False)
    pp = pd.DataFrame(
        l,
        columns=[
            "star",
            "sector",
            "hourly_points",
            "mad_ppm",
            "top_days",
            "power_max",
            "power_orbit",
            "power_harmonic",
        ],
    )
    pp.to_csv(out / "rotation.csv", index=False)
    print(pp.round(3).to_string(index=False))
