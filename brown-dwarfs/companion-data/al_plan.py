"""Observing forecast only. Nothing here is a measured RV or an observation request."""
from itertools import combinations

import numpy as np
from astropy.coordinates import get_sun
from astropy.time import Time
from scipy.stats import chi2, ncx2

from aljoint import B
from inventory import read, save
from orbits import JD, TAU, ecc_anomaly
from spectra import PARANAL


def visibility():
    # Coarse geometry at Paranal on the first and fifteenth of each month.
    # Greenwich sidereal angle below is a planning approximation.
    days = Time(
        [f"{2027+k//12:04d}-{1+k%12:02d}-{d:02d}" for k in range(27) for d in (1, 15)], scale="utc"
    )
    dates = days.jd[:, None] + np.arange(-24, 73)[None, :] / 144.0
    t = Time(dates, format="jd", scale="utc")
    sun = get_sun(t)
    lat = PARANAL.lat.radian
    lst = np.deg2rad(
        (280.46061837 + 360.98564736629 * (dates - 2451545.0) + PARANAL.lon.deg) % 360.0
    )

    def alt(a, b):
        return np.rad2deg(
            np.arcsin(np.sin(lat) * np.sin(b) + np.cos(lat) * np.cos(b) * np.cos(lst - a))
        )

    dark = alt(sun.ra.radian, sun.dec.radian) < -18.0
    high = alt(*np.deg2rad([float(B["ra"]), float(B["dec"])])) > 30.0
    rows = []
    for i in range(len(days)):
        ok = dark[i] & high[i]
        if ok.sum() < 6:
            continue
        idx = np.flatnonzero(ok)
        rows.append(
            dict(
                date=days[i].isot[:10],
                tcb=np.mean(t[i, ok].tcb.jd) - JD,
                night_hours=ok.sum() / 6.0,
                first_utc=t[i, idx[0]].isot[:16],
                last_utc=t[i, idx[-1]].isot[:16],
            )
        )
    return rows


def predict(draws, t):
    col = lambda k: np.asarray([float(d[k]) for d in draws])[:, None]
    p, k, e, w, m, r, i, o = map(
        col, ["period", "K", "ecc", "omega", "longitude", "relative_axis", "cosi", "node"]
    )
    an = ecc_anomaly(t / p + (m - w) / TAU, e)
    c = np.cos(an)
    s = np.sin(an)
    x = c - e
    y = np.sqrt(1.0 - e * e) * s
    u = x * np.cos(w) - y * np.sin(w)
    v = y * np.cos(w) + x * np.sin(w)
    rv = k * (u / (1.0 - e * c) + e * np.cos(w))
    east = u * np.sin(o) + v * i * np.cos(o)
    north = u * np.cos(o) - v * i * np.sin(o)
    return rv, r * np.hypot(east, north)


def main():
    obs = visibility()
    table = read("results/al_samples.csv")
    models = sorted(set(r["model"] for r in table))
    assert len(models) == 4
    span = np.array([r["tcb"] for r in obs])
    forecast = []
    pairs = []
    curves = {}
    for model in models:
        vel, sep = predict([r for r in table if r["model"] == model], span)
        curves[model] = vel
        for j, r in enumerate(obs):
            a, b, c = np.quantile(sep[:, j], [0.10, 0.5, 0.9])
            forecast.append(
                dict(model=model, **r, separation_q10=a, separation_q50=b, separation_q90=c)
            )
        for i, j in combinations(range(len(obs)), 2):
            if span[j] - span[i] < 60.0:
                continue
            dv = abs(vel[:, i] - vel[:, j])
            a, b, c, d = np.quantile(dv, [0.10, 0.25, 0.50, 0.90])
            pairs.append(
                dict(
                    model=model,
                    first=obs[i]["date"],
                    second=obs[j]["date"],
                    days=span[j] - span[i],
                    diff_q10=a,
                    diff_q25=b,
                    diff_q50=c,
                    diff_q90=d,
                    p_above_2=np.mean(dv > 2.0),
                )
            )
    ranked = []
    for k in sorted(set((r["first"], r["second"]) for r in pairs)):
        z = [r for r in pairs if (r["first"], r["second"]) == k]
        ranked.append(
            dict(
                first=k[0],
                second=k[1],
                days=z[0]["days"],
                worst_q10=min(a["diff_q10"] for a in z),
                worst_q25=min(a["diff_q25"] for a in z),
                min_med=min(a["diff_q50"] for a in z),
                max_med=max(a["diff_q50"] for a in z),
                min_prob_2=min(a["p_above_2"] for a in z),
            )
        )
    ranked.sort(key=lambda r: -r["worst_q25"])
    save("results/al_visibility.csv", forecast)
    save("results/al_forecast.csv", pairs)
    save("results/al_dates.csv", ranked)
    print(ranked[0])
    # Starting with the robust two-night choice, add nights one at a time.
    # Select by minimum mean power over the four models at 1 km/s.
    index = {r["date"]: j for j, r in enumerate(obs)}
    base = [index[ranked[0][k]] for k in ("first", "second")]

    def power(c, ii, err):
        n = len(ii)
        nc = np.var(c[:, ii], axis=1) * n / err ** 2
        return ncx2.sf(chi2.isf(0.01, n - 1), n - 1, nc)

    plans = []
    while len(base) <= 5:
        for model, c in curves.items():
            for err in (0.25, 0.5, 1.0, 1.5, 2.0):
                p = power(c, base, err)
                plans.append(
                    dict(
                        model=model,
                        nights=len(base),
                        error_kms=err,
                        dates="|".join(obs[j]["date"] for j in sorted(base)),
                        avg_detect=p.mean(),
                        lower_decile_power=np.quantile(p, 0.1),
                        median_span=np.median(np.ptp(c[:, base], axis=1)),
                        threshold=0.01,
                    )
                )
        if len(base) == 5:
            break
        ok = [i for i, t in enumerate(span) if np.min(abs(t - span[base])) >= 45.0]
        base.append(
            max(ok, key=lambda i: min(power(c, base + [i], 1.0).mean() for c in curves.values()))
        )
    save("results/al_cadence.csv", plans)
    for n in range(2, 6):
        r = [a for a in plans if a["error_kms"] == 1 and a["nights"] == n]
        print(n, r[0]["dates"], min(a["avg_detect"] for a in r), max(a["avg_detect"] for a in r))


if __name__ == "__main__":
    main()
