"""Two years in mainland China time, including topocentric light-time corrections."""

from datetime import datetime, timezone, timedelta
from pathlib import Path
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
base = Path(__file__).resolve().parent
out = base / "results"
models = base.parent / "results"
star = SkyCoord(117.99048135276, 18.1263764157, unit="deg")
site = EarthLocation.from_geodetic(93.8961 * u.deg, 38.6068 * u.deg, 4200 * u.m)
geo = EarthLocation.from_geocentric(0, 0, 0, unit="m")
local = timezone(timedelta(hours=8))
first, last = (Time(datetime(y, 12, 24, tzinfo=local)).utc.jd for y in (2026, 2028))


def stamp(x, tz=local, sec=False):
    if not np.isfinite(x):
        return ""
    z = Time(float(x), format="jd", scale="utc").to_datetime(timezone=tz)
    return (z + timedelta(seconds=0.5 if sec else 30)).strftime(
        "%Y-%m-%d %H:%M:%S" if sec else "%Y-%m-%d %H:%M"
    )


def utc(t, where):
    a = Time(t + 2457000, format="jd", scale="tdb", location=where)
    b = a
    for _ in range(3):
        b = a - b.light_travel_time(star, kind="barycentric")
    return b.utc.jd


def bjd(mjd):
    t = Time(mjd, format="mjd", scale="utc", location=geo)
    return (t.tdb + t.light_travel_time(star, kind="barycentric")).jd - 2457000


def samples(df, cycles, back):
    t = (df.occ if back else df.tc).to_numpy() + np.array(cycles)[
        :, None
    ] * df.P.to_numpy()
    if back:
        b = df.b_occ.to_numpy()
        r = (df.R2 / df.R1).to_numpy()
        outer = df.tau_occ.to_numpy() * np.sqrt((1 + r) ** 2 - b * b)
        inner = df.tau_occ.to_numpy() * np.sqrt((1 - r) ** 2 - b * b)
    else:
        outer = df.D_h.to_numpy() / 48
        inner = outer
    return t, outer, inner


def quantiles(df, cycles, back):
    t, outer, inner = samples(df, cycles, back)
    return np.c_[
        np.quantile(t - outer, 0.025, axis=1),
        np.quantile(t, [0.025, 0.16, 0.5, 0.84, 0.975], axis=1).T,
        np.quantile(t + outer, 0.975, axis=1),
        np.quantile(t - inner, 0.975, axis=1),
        np.quantile(t + inner, 0.025, axis=1),
    ]


def table(back):
    cycles = np.arange(108, 185)
    one, two = [pd.read_csv(models / (k + ".csv.gz")) for k in ["native", "inflated"]]
    qs = [quantiles(df, cycles, back) for df in (one, two)]
    q = qs[0].copy()
    q[:, [0, 1, 8]] = np.minimum(q[:, [0, 1, 8]], qs[1][:, [0, 1, 8]])
    q[:, [5, 6, 7]] = np.maximum(q[:, [5, 6, 7]], qs[1][:, [5, 6, 7]])
    loc = geo if back else site
    a = utc(q, loc)
    keep = (a[:, 3] >= first) & (a[:, 3] < last)
    cycles, a, q = cycles[keep], a[keep], q[keep]
    center = Time(a[:, 3], format="jd", scale="utc", location=loc)
    sun = get_sun(center)
    moon = get_body("moon", center, location=loc)
    ssep = sun.separation(star.transform_to(sun.frame)).deg
    msep = moon.separation(star.transform_to(moon.frame)).deg
    alt = AltAz(obstime=center, location=site, pressure=0 * u.hPa)
    if not back:
        h0 = star.transform_to(alt).alt.deg
        mh = moon.transform_to(alt).alt.deg
        sh = sun.transform_to(alt).alt.deg
        dt = np.arange(-210, 211)
        grid = Time(
            (a[:, 3, None] + dt / 1440).ravel(), format="jd", scale="utc", location=site
        )
        altgrid = AltAz(obstime=grid, location=site, pressure=0 * u.hPa)
        heights = star.transform_to(altgrid).alt.deg.reshape(len(a), -1)
        sunshine = get_sun(grid).transform_to(altgrid).alt.deg.reshape(len(a), -1)
    else:
        times = Time(
            (a[:, 3, None] + np.arange(-3, 3.01, 0.5) / 24).ravel(),
            format="jd",
            scale="utc",
            location=geo,
        )
        sol = get_sun(times)
        lun = get_body("moon", times, location=geo)
        near_sun = (
            sol.separation(star.transform_to(sol.frame)).deg.reshape(len(a), -1).min(1)
        )
        near_moon = (
            lun.separation(star.transform_to(lun.frame)).deg.reshape(len(a), -1).min(1)
        )
    altmid = utc(qs[1][keep, 3], loc)
    rows = []
    for i, n in enumerate(cycles):
        z = a[i]
        t = z[3]
        r = dict(
            cycle=n,
            btjd_tdb=q[i, 3],
            mid_cst=stamp(t),
            mid025_cst=stamp(z[1]),
            mid975_cst=stamp(z[5]),
            mid68_half_min=(z[4] - z[2]) * 720,
            mid_utc=stamp(t, timezone.utc, True),
            mid025_utc=stamp(z[1], timezone.utc),
            mid975_utc=stamp(z[5], timezone.utc),
            delta_large_min=(altmid[i] - t) * 1440,
            first025_cst=stamp(z[0]),
            last975_cst=stamp(z[6]),
            first025_utc=stamp(z[0], timezone.utc),
            last975_utc=stamp(z[6], timezone.utc),
            moon_dist_deg=msep[i],
            sun_dist_deg=ssep[i],
        )
        if back:
            r.update(
                safe_total_start_utc=stamp(z[7], timezone.utc, True),
                safe_total_end_utc=stamp(z[8], timezone.utc, True),
                pre_post_utc=stamp(t - 96 / 1440, timezone.utc)
                + " / "
                + stamp(t + 96 / 1440, timezone.utc),
                min_sun_deg=near_sun[i],
                min_moon_deg=near_moon[i],
                priority="solar_exclusion"
                if near_sun[i] < 60.3
                else "moon_review"
                if near_moon[i] < 20
                else "preferred"
                if near_sun[i] > 90 and near_moon[i] > 45
                else "possible",
            )
        else:
            good = (heights[i] >= 30) & (sunshine[i] <= -18)
            left = (z[0] - t) * 1440
            right = (z[6] - t) * 1440
            idx = dt[good & (dt >= left - 45) & (dt <= right + 45)]
            lo, hi = (float(idx[0]), float(idx[-1])) if len(idx) else (np.nan, np.nan)
            full = lo <= np.ceil(left) and hi >= np.floor(right)
            flag = (
                "full"
                if full and lo <= np.ceil(left - 45) and hi >= np.floor(right + 45)
                else "pulse_only"
                if full
                else "part"
                if lo <= right and hi >= left
                else "none"
            )
            if flag == "none":
                lo = hi = np.nan
            r.update(
                priority=flag,
                alt_mid_deg=h0[i],
                sun_mid_deg=sh[i],
                moon_alt_deg=mh[i],
                left_min=lo,
                right_min=hi,
                start_cst=stamp(t + lo / 1440),
                end_cst=stamp(t + hi / 1440),
                pulse_left_min=left,
                pulse_right_min=right,
            )
        rows.append(r)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    out.mkdir(exist_ok=True)
    for back in (False, True):
        k = "back" if back else "front"
        tb = table(back)
        tb.to_csv(out / (k + ".csv"), index=False, float_format="%.9f")
        print(k, tb.priority.value_counts().to_dict(), flush=True)
        print(
            tb[tb.priority.isin(["full", "pulse_only"] if not back else ["preferred"])][
                (
                    [
                        "cycle",
                        "mid_cst",
                        "start_cst",
                        "end_cst",
                        "alt_mid_deg",
                        "moon_dist_deg",
                        "moon_alt_deg",
                    ]
                    if not back
                    else ["cycle", "mid_utc", "min_sun_deg", "min_moon_deg"]
                )
            ]
            .round(2)
            .to_string(index=False),
            flush=True,
        )
