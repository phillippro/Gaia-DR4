"""Two previously reported targets. Compare ephemerides and raw apertures with no peak selection."""

import sys

from astropy.io import fits
from astropy.time import Time
from scipy.optimize import least_squares

from orbit import *

A = 668547707285277440
B = 5583084926455785728


def rv_phase():
    rv = fits.getdata(base / "inputs/obj558_rv.fits")
    assert (rv["source_id"] == B).all()
    d = rv[rv["rv_validity_flag"] & ~rv["rv_assumed_sb2"]]
    y = d["radial_velocity"].astype(float)
    sig = d["radial_velocity_error"].astype(float)
    t = (
        Time(
            d["obs_time_rv"].astype(float) + 2455197.5, format="jd", scale="tcb"
        ).tdb.jd
        - 2457000
    )

    def res(q):
        p, tc, k, g = q
        return (g - k * np.sin(2 * np.pi * (t - tc) / p) - y) / np.hypot(sig, 1)

    m = least_squares(res, [16.618989, 937.56, 61, -15], loss="soft_l1")
    cov = np.linalg.inv(m.jac.T @ m.jac) * max(1, 2 * m.cost / (len(y) - 4))
    p, t0, k, g = m.x
    vec = np.array([165, 1, 0, 0])
    ep = 165 * p + t0
    return {
        "n_raw": len(rv),
        "n_valid": len(t),
        "P": p,
        "t0": t0,
        "sp": cov[0, 0] ** 0.5,
        "st0": cov[1, 1] ** 0.5,
        "K": k,
        "g": g,
        "ep165": ep,
        "s165": (vec @ cov @ vec) ** 0.5,
        "rms": np.std(res(m.x) * np.hypot(sig, 1)),
    }


def diff(y, t, c, h):
    # Linear continuum from two flanks. Times in units of the adopted full width.
    u = (t - c) / h
    j = abs(u) <= 0.5
    l = (u < -0.65) & (u >= -1.8)
    r = (u > 0.65) & (u <= 1.8)
    if min(j.sum(), l.sum(), r.sum()) < 3:
        return np.nan, np.nan
    off = l | r
    X = np.array([np.ones_like(u), u]).T
    b = np.linalg.lstsq(X[off], y[off], rcond=None)[0]
    a = X[j].mean(axis=0)
    sigma = np.std(y[off] - X[off] @ b, ddof=2) * np.sqrt(
        1 / j.sum() + a @ np.linalg.inv(X[off].T @ X[off]) @ a
    )
    return np.mean(y[j] - X[j] @ b), sigma


def rec(sid, tag, p, t0, h, d, ap):
    rows = []
    h = h / 24
    for sec, q in d.groupby("sector"):
        t = q.t.to_numpy()
        f = (q.flux.to_numpy() - 1) * 1e6
        for k in np.unique(np.rint((t - t0) / p).astype(int)):
            c = t0 + k * p
            if sid == A and abs(c - 2561.2739) < 0.25:
                continue  # external asteroid veto
            side = (abs(t - c) <= h * 1.8) & (abs(t - c) > h * 0.65)
            if not side.any():
                continue
            use = np.ones(len(t), bool)
            if "cx" in q:
                dr = np.hypot(
                    q.cx - np.median(q.cx[side]), q.cy - np.median(q.cy[side])
                )
                use = (dr < 0.05).values
            y, sig = diff(f[use], t[use], c, h)
            if np.isfinite(y) and sig > 0:
                rows.append(
                    {
                        "source_id": sid,
                        "ephem": tag,
                        "aperture": ap,
                        "sector": sec,
                        "tc": c,
                        "cycle": k,
                        "ppm": y,
                        "sigma": sig,
                        "width_h": 24 * h,
                    }
                )
    return rows


def main(path):
    rv = rv_phase()
    print(rv)
    pd.DataFrame([rv]).to_csv(base / "results/rv558.csv", index=False)
    cfg = [
        (A, "published", 10.2985747, 3271.875553, 2.0),
        (B, "published", 16.618589, 3679.654413, 3.35),
        (B, "Gaia", 16.618989, 3679.69608, 3.35),
        (B, "RVS", rv["P"], rv["t0"], 3.35),
    ]
    events = []
    for sid, label, p, tc, h in cfg:
        for ap in ["ap3", "ap5", "ap9", "qlp"]:
            fn = (
                "qlp_" + str(sid)
                if ap == "qlp"
                else ("second_" if sid == A else "") + ap
            ) + ".csv.gz"
            d = pd.read_csv(path / fn)
            events.extend(rec(sid, label, p, tc, h, d, ap))
    t = pd.DataFrame(events)
    t.to_csv(base / "results/reported_events.csv", index=False)
    rows = []
    for (sid, tag, ap), q in t.groupby(["source_id", "ephem", "aperture"]):
        w = q.sigma**-2
        z = np.average(q.ppm, weights=w)
        se = w.sum() ** -0.5
        loo = [q[q.sector != s].ppm.median() for s in q.sector.unique()]
        rows.append(
            {
                "source_id": sid,
                "ephem": tag,
                "aperture": ap,
                "total": len(q),
                "positive": (q.ppm > 0).sum(),
                "med": q.ppm.median(),
                "mu": z,
                "white_err": se,
                "median_loo_min": min(loo),
                "median_loo_max": max(loo),
            }
        )
    a = pd.DataFrame(rows)
    a.to_csv(base / "results/apertures.csv", index=False)
    print(a.round(1).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
