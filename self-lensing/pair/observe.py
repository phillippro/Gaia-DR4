"""Posterior predictive intervals at Lenghu. Times shown as mainland China standard time."""

from datetime import datetime, timedelta, timezone

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time
from astropy.utils import iers

from transit import out, sky, targets

iers.conf.auto_download = False
iers.conf.auto_max_age = None
site = EarthLocation.from_geodetic(93.8961 * u.deg, 38.6068 * u.deg, 4200 * u.m)
cst = timezone(timedelta(hours=8))
first = Time(datetime(2026, 12, 24, tzinfo=cst)).utc.jd
last = Time(datetime(2027, 12, 24, tzinfo=cst)).utc.jd
step = 2 / 1440


def utc(btjd, star):
    # Iterate inverse barycentric light-time rather than identifying BJD with UTC.
    t = Time(btjd + 2457000, format="jd", scale="tdb", location=site)
    x = t
    for _ in range(3):
        x = t - x.light_travel_time(star, kind="barycentric")
    return x.utc.jd


def stamp(t):
    return (
        Time(float(t), format="jd", scale="utc").to_datetime(timezone=cst)
        + timedelta(seconds=30)
    ).strftime("%Y-%m-%d %H:%M")


def intersect(times, mask, lo, hi):
    sel = mask & (times >= lo) & (times <= hi)
    if not np.any(sel):
        return "", 0
    a = np.where(sel)[0]
    runs = np.split(a, np.where(np.diff(a) > 1)[0] + 1)
    desc = " | ".join(stamp(times[q[0]]) + " – " + stamp(times[q[-1]]) for q in runs)
    return desc, int(len(a) * 2)


def events(s, df):
    tar = SkyCoord(*sky[s], unit="deg")
    p = df.P.to_numpy()
    tc = df.tc.to_numpy()
    d = df.D_h.to_numpy() / 48
    start = int(np.floor((first - 2457000 - np.median(tc)) / np.median(p)))
    cycles = np.arange(start, start + 41)
    t = tc[None, :] + cycles[:, None] * p
    q = np.column_stack(
        [
            np.quantile(t - d, 0.025, axis=1) - 45 / 1440,
            np.quantile(t - d, 0.025, axis=1),
            np.quantile(t, [0.025, 0.16, 0.5, 0.84, 0.975], axis=1).T,
            np.quantile(t + d, 0.975, axis=1),
            np.quantile(t + d, 0.975, axis=1) + 45 / 1440,
        ]
    )
    a = utc(q.ravel(), tar).reshape(q.shape)
    sel = (a[:, 4] >= first) & (a[:, 4] < last)
    a = a[sel]
    q = q[sel]
    t = t[sel]
    cycles = cycles[sel]
    grid = a[:, 4, None] + np.arange(-360, 361) * step
    when = Time(grid.ravel(), format="jd", scale="utc", location=site)
    horiz = AltAz(obstime=when, location=site, pressure=0 * u.hPa)
    h = tar.transform_to(horiz).alt.deg.reshape(grid.shape)
    sun = get_sun(when).transform_to(horiz).alt.deg.reshape(grid.shape)
    center = Time(a[:, 4], format="jd", scale="utc", location=site)
    moon = get_body("moon", center, location=site)
    sep = moon.separation(tar.transform_to(moon.frame)).deg
    moonalt = moon.transform_to(AltAz(obstime=center, location=site)).alt.deg
    rows = []
    for i, n in enumerate(cycles):
        v = grid[i]
        z = a[i]
        high = (h[i] >= 30) & (sun[i] <= -18)
        low = (h[i] >= 15) & (sun[i] <= -12)
        good, mins = intersect(v, high, z[0], z[8])
        backup, mins2 = intersect(v, low, z[0], z[8])
        core = (v >= z[1]) & (v <= z[7])
        assert core.any()
        desired = (v >= z[0]) & (v <= z[8])
        ok = high if s == "A" else low
        # Shift draws to site UTC with light-time correction local to each event.
        u0 = t[i] + z[4] - q[i, 4]
        left = np.searchsorted(v, u0 - d - 45 / 1440)
        right = np.searchsorted(v, u0 + d + 45 / 1440, side="right")
        cumul = np.r_[0, np.cumsum(~ok)]
        allbase = (
            (cumul[right] == cumul[left])
            & (u0 - d - 45 / 1440 > v.min())
            & (u0 + d + 45 / 1440 < v.max())
        )
        med = np.interp(u0, v, ok.astype(float), left=0, right=0)
        idx = np.flatnonzero(ok & core)
        level = "none"
        if s == "B":
            if len(idx):
                level = "low_only"
        elif high[desired].all():
            level = "full"
        elif high[core].all():
            level = "pulse_only"
        elif len(idx):
            level = "part"
        elif (low & core).any():
            level = "low_only"
        rows.append(
            {
                "tic": targets[s],
                "cycle": int(n),
                "btjd_tdb": q[i, 4],
                "mid_cst": stamp(z[4]),
                "mid025_cst": stamp(z[2]),
                "mid975_cst": stamp(z[6]),
                "mid68_half_min": (z[5] - z[3]) * 720,
                "first025_cst": stamp(z[1]),
                "last975_cst": stamp(z[7]),
                "start_cst": stamp(z[0]),
                "end_cst": stamp(z[8]),
                "alt_mid_deg": h[i, 360],
                "sun_mid_deg": sun[i, 360],
                "moon_dist_deg": sep[i],
                "moon_alt_deg": moonalt[i],
                "priority": level,
                "high_cst": good,
                "high_minutes": mins,
                "low_cst": backup,
                "low_minutes": mins2,
                "center_visible_frac": med.mean(),
                "full_with_baseline_frac": allbase.mean(),
                "threshold_deg": 30 if s == "A" else 15,
            }
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    tb = pd.concat(
        [events(s, pd.read_csv(out / f"posterior_{s}1.csv.gz")) for s in "AB"]
    )
    tb.to_csv(out / "conjunctions.csv", index=False, float_format="%.8f")
    print(tb.groupby(["tic", "priority"]).size())
    print(
        tb.query("priority!='none'")[
            [
                "tic",
                "cycle",
                "mid_cst",
                "mid68_half_min",
                "alt_mid_deg",
                "moon_dist_deg",
                "moon_alt_deg",
                "priority",
                "start_cst",
                "end_cst",
                "full_with_baseline_frac",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
