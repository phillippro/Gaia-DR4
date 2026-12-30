"""Physical windows. Geometric altitudes, 3-min cadence. All grid points are UTC at the site."""

import numpy as np
import pandas as pd
from pathlib import Path
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_body, get_sun
from astropy.utils import iers
from astropy.coordinates.erfa_astrom import erfa_astrom, ErfaAstromInterpolator
from multiprocessing import Pool

iers.conf.auto_download = False
iers.conf.auto_max_age = None
D = Path(__file__).resolve().parent
# instrument, physical site, lon, lat, elevation, 1-min white, OU RMS, target fraction, p usable
instr = [
    ("Tianyu", "Lenghu", 93.8961, 38.6068, 4200, 2000, 300, 0.90, 0.65),
    ("Milankovic", "Vidojevica", 21.555667, 43.14017, 1150, 1550, 320, 0.97, 0.25),
    ("TRAPPIST-N", "Oukaimeden", -7.8664, 31.2061, 2751, 3200, 500, 0.95, 0.60),
    ("SPECULOOS-N", "Teide", -16.5114, 28.3004, 2440, 2000, 340, 0.98, 0.65),
    ("TRAPPIST-S", "La_Silla", -70 - 44 / 60, -29.25, 2400, 3200, 500, 0.995, 0.75),
    ("SPECULOOS-S", "Paranal", -70.39057, -24.61596, 2490, 2000, 340, 0.995, 0.75),
    ("NGTS8", "Paranal", -70.4, -24.6, 2440, 7500 / np.sqrt(8), 380, 0.98, 0.75),
]
stars = {"N": (333.679991, 40.083388), "S": (102.073642, -33.017858)}


def run(arg):
    tag, i = arg[:2]
    label, site, lon, lat, alt, white, red, frac, p = instr[i]
    src = SkyCoord(*stars[tag], unit="deg")
    if 90 - abs(lat - src.dec.deg) < 30:
        return [], []
    loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, alt * u.m)
    a = np.load("network_draws_" + tag + ".npz")
    cs = np.arange(345, 360) if tag == "N" else np.arange(47, 66)
    if len(arg) == 3:
        cs = np.array(arg[2])
    tc = a["tc"][:, None] + a["P"][:, None] * cs
    est = a["tcfit"][:, None] + a["Pfit"][:, None] * cs
    if len(arg) == 3:
        est = tc
    mid = np.median(tc, axis=0)
    t = Time(mid + 2457000, scale="tdb", format="jd", location=loc)
    q = t
    for _ in range(3):
        q = t - q.light_travel_time(src)
    qm = np.rint(q.utc.unix / 60).astype("int64")
    grid = Time(
        (qm[:, None] + np.arange(-30 * 60, 30 * 60 + 1, 3)) * 60,
        format="unix",
        scale="utc",
        location=loc,
    )
    with erfa_astrom.set(ErfaAstromInterpolator(20 * u.min)):
        f = AltAz(obstime=grid, location=loc, pressure=0 * u.hPa)
        al = src.transform_to(f).alt.deg
        sun = get_sun(grid).transform_to(f).alt.deg
    times = []
    keys = []
    for k, c in enumerate(cs):
        ix = np.flatnonzero((al[k] >= 30.01) & (sun[k] <= -15.01))
        for z in np.split(ix, np.where(np.diff(ix) > 1)[0] + 1):
            if len(z) < 21:
                continue
            keys.append((k, c))
            times.append([grid[k, z[0]].utc.jd, grid[k, z[-1]].utc.jd])
    t = Time(np.array(times), format="jd", scale="utc", location=loc)
    ab = (t.tdb + t.light_travel_time(src)).jd - 2457000
    mn = Time(np.array(times).mean(axis=1), format="jd", scale="utc", location=loc)
    moon = get_body("moon", mn, location=loc)
    sep = moon.separation(src.transform_to(moon.frame)).deg
    moonalt = moon.transform_to(AltAz(obstime=mn, location=loc)).alt.deg
    geo = Time(mn.jd, format="jd", scale="utc")
    illum = 0.5 * (1 - np.cos(get_body("moon", geo).separation(get_sun(geo)).rad))
    rows = []
    centers = []

    def dt(s):
        return pd.Timestamp(s, unit="s").round("min").strftime("%Y-%m-%d %H:%M")

    for j, ((k, c), (lo, hi)) in enumerate(zip(keys, ab)):
        upper = (150 if tag == "N" else 180) / 1440.0
        if (
            not np.any((est[:, k] + upper > lo) & (est[:, k] - upper < hi))
            and not lo - upper < mid[k] < hi + upper
        ):
            continue
        sky = 1 + 0.6 * illum[j] * max(0, np.sin(np.deg2rad(moonalt[j]))) * np.exp(
            -sep[j] / 65
        )
        month = mn[j].utc.datetime.month
        keep = 0.70 if site == "Paranal" and 4 <= month <= 9 else p
        cut = bool(i == 1 and illum[j] > 0.80)
        rows.append(
            dict(
                target=tag,
                cycle=c,
                index=i,
                instrument=label,
                site=site,
                center_UTC=dt(qm[k] * 60),
                start_UTC=dt(t[j, 0].unix),
                end_UTC=dt(t[j, 1].unix),
                lo=lo,
                hi=hi,
                moon_alt=moonalt[j],
                sep=sep[j],
                illum=illum[j],
                sky_factor=sky,
                weather_p=keep,
                moon_block=cut,
                white=white,
                red=red,
                dilution=frac,
            )
        )
    for k, c in enumerate(cs):
        centers.append(
            dict(
                target=tag,
                cycle=c,
                center_UTC=dt(qm[k] * 60),
                center_Beijing=dt(qm[k] * 60 + 8 * 3600),
                center_btjd=mid[k],
                rpc16_min=np.quantile(tc[:, k] - mid[k], 0.16) * 1440,
                rpc84_min=np.quantile(tc[:, k] - mid[k], 0.84) * 1440,
            )
        )
    return rows, centers


if __name__ == "__main__":
    with Pool(5) as pool:
        tables = pool.map(run, [(s, i) for s in stars for i in range(7)])
    v = pd.DataFrame([row for a, b in tables for row in a]).sort_values(
        ["target", "cycle", "index"]
    )
    v.to_csv(D / "windows.csv", index=False, float_format="%.12f")
    c = pd.DataFrame([row for a, b in tables for row in b]).drop_duplicates(
        ["target", "cycle"]
    )
    c.to_csv(D / "centers.csv", index=False, float_format="%.12f")
    print(
        v.pivot_table(
            index=["target", "cycle", "center_UTC"],
            columns="instrument",
            values="weather_p",
        ).to_string()
    )
