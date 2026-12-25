"""Refit the telluric wavelength reference after estimating the moving stellar lines."""
import numpy as np
import pandas as pd

from atmosphere import Sky, fit_tau, gfilter
from calibrate import NAMES, load
from cd_velocity import accumulate, check, estimate, get, segments, source
from inventory import save


def refine(d, t, data, rv, passno):
    sky = Sky()
    hdr, orig = load()
    out = data.copy()
    cal = t.copy()
    train = d.published.values
    for h in range(data.shape[1]):
        subs = [
            source(*q, v, lo=0.45, max_deriv=0.35) if q[0, 0] > 0 else None
            for q, v in zip(data[:, h], d.bary_kms)
        ]
        start = np.median([a[0][0] for a in subs if a is not None]) - 100.0
        grid = np.arange(start, start + 2320.0, 1.0)
        z, w = accumulate(subs, grid, rv, train)
        ztot = z.sum(0)
        wtot = w.sum(0)
        for i, s in enumerate(subs):
            if s is None or not np.isfinite(rv[i]) or d.pix_snr[i] < 4:
                continue
            u = gfilter(wtot - w[i], 1.6)
            star = gfilter(ztot - z[i], 1.6) / np.maximum(u, 1.0)
            star = np.where(u > max(0.08 * np.median(u), 5.0), star, 0.0)
            loc = np.interp(s[0] - rv[i], grid, star, left=0.0, right=0.0) + 1.0
            params = t.loc[(h, i), NAMES].values
            lam, y, err, valid, tr, dt = data[i, h]
            f = fit_tau(
                orig[i, h, 0],
                y,
                err,
                valid > 0,
                sky,
                air=d.airmass[i],
                star=loc,
                init=params,
                niter=7,
                inflate=0.020,
            )
            if f is None:
                continue
            par, se, lam, tr, dt, res = f
            out[i, h] = np.array([lam, y, err, valid, tr, dt])
            cal.loc[(h, i), NAMES] = par
            cal.loc[(h, i), [k + "_se" for k in NAMES]] = se
            cal.loc[(h, i), "resid"] = res
        if h % 5 == 0:
            print("Pass", passno, "detector", h, flush=True)
    return cal, out


def offsets(v, train):
    v = v - np.nanmedian(v[train])
    return np.where(train, np.nan_to_num(v), 0.0)


def run():
    d, t, a = get()
    q = pd.read_csv("results/cd_segments.csv")
    base, _ = check(d, q, "first")
    records = [base]
    alltimes = []
    rv = offsets(estimate(q, len(d))[0], d.published.values)
    for passno in (1, 2):
        t, a = refine(d, t, a, rv, passno)
        pq = segments(d, t, a, rv)
        pq.to_csv(f"results/cd_pass{passno}.csv", index=False)
        sample, ts = check(d, pq, f"pass {passno}")
        records.append(sample)
        alltimes.append(ts)
        rv = offsets(estimate(pq, len(d))[0], d.published.values)
        np.save("scratch/cd_refined.npy", a)
        t.reset_index().to_csv("results/cd_calibrated.csv", index=False)
    print("Variations", flush=True)
    for label, lo, width in [
        ("nominal", 0.84, 1.8),
        ("narrow", 0.92, 1.8),
        ("wide", 0.65, 1.8),
        ("smooth", 0.84, 2.7),
        ("fine", 0.84, 1.2),
    ]:
        q = segments(d, t, a, rv, lo=lo, sigma=width)
        if label == "nominal":
            q.to_csv("results/cd_final_segments.csv", index=False)
        cfg = [(label, {})]
        if label == "nominal":
            cfg += [
                ("tight calibration", dict(max_wave=0.36)),
                ("independent offsets", dict(fitoffset=True)),
                ("detector 1 excluded", dict(omit=list(range(0, 21, 3)))),
                ("detector 2 excluded", dict(omit=list(range(1, 21, 3)))),
                ("detector 3 excluded", dict(omit=list(range(2, 21, 3)))),
                ("lower orders", dict(omit=list(range(11, 21)))),
                ("upper orders", dict(omit=list(range(11)))),
            ]
        for mode, opts in cfg:
            rec, tab = check(d, q, mode, **opts)
            records.append(rec)
            alltimes.append(tab)
    save("results/cd_variants.csv", records)
    pd.concat(alltimes).to_csv("results/cd_reductions.csv", index=False)


if __name__ == "__main__":
    run()
