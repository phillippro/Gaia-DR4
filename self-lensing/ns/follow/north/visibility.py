"""TIC 119830871. Forecasts only. All calendar bounds are UTC and Beijing time (UTC+8).
Require uninterrupted target altitude >=30 deg and Sun altitude <=-15 deg, no refraction,
with 30 minutes of baseline each side. No weather, telescope status, moon or flux cuts.
"""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun, get_body
from astropy.utils import iers
from astropy.coordinates.erfa_astrom import erfa_astrom, ErfaAstromInterpolator
from multiprocessing import Pool

iers.conf.auto_download = False
iers.conf.auto_max_age = None
STAR = SkyCoord(333.679991 * u.deg, 40.083388 * u.deg)
# East longitude, latitude, height, IANA zone. Use decimal coordinates from TRAPPIST site.
SITES = [
    ("TRAPPIST-N", -7.8664, 31.2061, 2751, "Africa/Casablanca"),
    ("SPECULOOS-N", -16.5114, 28.3004, 2440, "Atlantic/Canary"),
    (
        "SAINT-EX",
        -(115 + 27 / 60 + 49 / 3600),
        31 + 2 / 60 + 39 / 3600,
        2830,
        "America/Tijuana",
    ),
]


def report(args):
    cfg, path = args
    name, lon, lat, h, zone = cfg
    place = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
    d = pd.read_csv(path)
    p, t, b, dur, w = d[["P", "tc", "b", "duration_h", "wt"]].to_numpy().T
    w = w / w.sum()
    cross = b < 1
    pc = w @ cross
    bounds = Time(["2027-01-01", "2029-01-01"], scale="utc").jd
    cycles = np.arange(300, 410)
    base = t[:, None] + p[:, None] * cycles
    mid = np.median(base, axis=0) + 2457000
    use = (mid >= bounds[0]) & (mid < bounds[1])
    assert len(cycles[use]) == 69
    # Every draw with both baselines is within one day of the nominal reference time in UTC.
    assert (
        np.max(abs(base[:, use] + 2457000 - mid[use]) + dur[:, None] / 48 + 0.5 / 24)
        < 0.98
    )
    base, mid, cycles = base[:, use], mid[use], cycles[use]

    def time(j):
        return Time(j, format="jd", scale="utc", location=place)

    def frame(a):
        return AltAz(obstime=a, location=place, pressure=0 * u.hPa)

    def score(j):
        a = time(j)
        alt = frame(a)
        return np.minimum(
            STAR.transform_to(alt).alt.deg - 30,
            -15 - get_sun(a).transform_to(alt).alt.deg,
        )

    def bary(j):
        a = time(j)
        return a.tdb.jd - 2457000 + a.light_travel_time(STAR).to_value(u.day)

    # 15 min brackets over +/-36 h around every nominal conjunction.
    grid = mid[:, None] + np.arange(-144, 145) / 96
    with erfa_astrom.set(ErfaAstromInterpolator(30 * u.minute)):
        yes = score(grid.ravel()).reshape(grid.shape) >= 0
    bad = []
    good = []
    ids = []
    for k, m in enumerate(yes):
        z = np.flatnonzero(m)
        if not len(z):
            continue
        for q in np.split(z, np.where(np.diff(z) > 1)[0] + 1):
            if q[0] == 0 or q[-1] == len(m) - 1:
                continue
            ids.append(k)
            bad.extend([grid[k, q[0] - 1], grid[k, q[-1] + 1]])
            good.extend([grid[k, q[0]], grid[k, q[-1]]])
    bad, good = np.array(bad), np.array(good)
    for _ in range(13):
        y = 0.5 * (bad + good)
        visible = score(y) >= 0
        bad, good = np.where(visible, bad, y), np.where(visible, y, good)
    # Inward minute rounding. Use integer Unix minutes, avoiding UTC midnight wrap.
    raw = np.clip(good.reshape(-1, 2), *bounds)
    start = np.ceil((raw[:, 0] - 2440587.5) * 1440).astype(int)
    end = np.floor((raw[:, 1] - 2440587.5) * 1440).astype(int)
    edges = np.column_stack([start + 30, end - 30])
    ab = bary((edges / 1440 + 2440587.5).ravel()).reshape(edges.shape)

    def stamp(x, z="UTC"):
        return (
            pd.to_datetime(x, unit="m", utc=True)
            .tz_convert(z)
            .strftime("%Y-%m-%d %H:%M")
        )

    rows = []
    masks = []
    for k, st, en, (a, c) in zip(ids, start, end, ab):
        x = base[:, k]
        sel = cross & (x - dur / 48 >= a) & (x + dur / 48 <= c)
        if not sel.any():
            continue
        masks.append(sel)
        prob = w @ sel
        rows.append(
            dict(
                site=name,
                cycle=cycles[k],
                start_UTC=stamp(st),
                end_UTC=stamp(en),
                start_Beijing=stamp(st, "Asia/Shanghai"),
                end_Beijing=stamp(en, "Asia/Shanghai"),
                start_local=stamp(st, zone),
                end_local=stamp(en, zone),
                timezone=zone,
                hours=(en - st) / 60,
                p_full=prob,
                p_full_given_cross=prob / pc,
                p_cross=pc,
                n_hit=sel.sum(),
                p_full_noTESS=sel.mean(),
                p_full_no56=sel @ d.wt_ex56,
            )
        )
    out = pd.DataFrame(rows)
    st, en = [
        Time(out[k + "_UTC"].tolist(), scale="utc", location=place).jd
        for k in ["start", "end"]
    ]
    assert np.min(score(np.r_[st, en])) >= 0
    now = time((st + en) / 2)
    alt = frame(now)
    moon = get_body("moon", now, location=place)
    out["target_alt_mid"] = STAR.transform_to(alt).alt.deg
    out["moon_alt_mid"] = moon.transform_to(alt).alt.deg
    out["moon_sep_mid"] = moon.separation(STAR.transform_to(moon.frame)).deg
    print(
        out.nlargest(4, "p_full")[
            [
                "site",
                "cycle",
                "start_UTC",
                "end_UTC",
                "start_Beijing",
                "end_Beijing",
                "p_full",
                "p_full_given_cross",
                "moon_alt_mid",
                "moon_sep_mid",
            ]
        ].to_string(index=False),
        flush=True,
    )
    return out, np.array(masks), w


def main(path, folder):
    with Pool(3) as pool:
        results = pool.map(report, [(v, path) for v in SITES])
    folder.mkdir(exist_ok=True, parents=True)
    df = pd.concat([r[0] for r in results], ignore_index=True)
    m = np.vstack([r[1] for r in results])
    w = results[0][2]
    df.sort_values(["site", "p_full"], ascending=[True, False]).to_csv(
        folder / "windows.csv", index=False, float_format="%.10g"
    )
    rows = []
    for i in df.nlargest(20, "p_full").index:
        for j in df.nlargest(20, "p_full").index:
            if i >= j or df.site[i] == df.site[j]:
                continue
            a, b = m[i], m[j]
            rows.append(
                dict(
                    site_A=df.site[i],
                    start_A_UTC=df.start_UTC[i],
                    cycle_A=df.cycle[i],
                    site_B=df.site[j],
                    start_B_UTC=df.start_UTC[j],
                    cycle_B=df.cycle[j],
                    same_cycle=df.cycle[i] == df.cycle[j],
                    p_either=(a | b) @ w,
                    p_both=(a & b) @ w,
                )
            )
    pair = pd.DataFrame(rows)
    pair.sort_values("p_either", ascending=False).to_csv(
        folder / "pairs.csv", index=False, float_format="%.10g"
    )
    print(pair.nlargest(4, "p_either").to_string(index=False))
    print(pair[pair.same_cycle].nlargest(3, "p_both").to_string(index=False))


if __name__ == "__main__":
    q = argparse.ArgumentParser()
    q.add_argument("draws", type=Path)
    q.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    a = q.parse_args()
    main(a.draws, a.out)
