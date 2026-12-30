"""NGTS, Paranal. B1 model is conditional on crossing. No telescope time is asserted."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, AltAz, get_sun, get_body, EarthLocation
from astropy.utils import iers
from astropy.coordinates.erfa_astrom import erfa_astrom, ErfaAstromInterpolator

iers.conf.auto_download = False
iers.conf.auto_max_age = None
D = Path(__file__).resolve().parent
site = EarthLocation.from_geodetic(-70.4 * u.deg, -24.6 * u.deg, 2440 * u.m)
target = SkyCoord(102.073642 * u.deg, -33.017858 * u.deg)


def stamp(t):
    return str((t + 0.2 * u.s).utc.isot)[:16].replace("T", " ")


def calculate(path, site=site, cycles=None):
    d = pd.read_csv(path)
    n = np.arange(44, 132) if cycles is None else np.asarray(cycles)
    tc = d.tc.to_numpy() + d.P.to_numpy() * n[:, None]
    half = d.D_h.to_numpy() / 48
    q = (
        np.quantile(tc, [0.025, 0.16, 0.84, 0.975], axis=1) - np.median(tc, axis=1)
    ) * 1440
    tv = Time(2457000 + np.median(tc, axis=1), format="jd", scale="tdb", location=site)
    t = tv
    for i in range(3):
        t = tv - t.light_travel_time(target)
    t = Time(
        np.round((t.utc.jd - 2400000.5) * 1440) / 1440 + 2400000.5,
        format="jd",
        scale="utc",
        location=site,
    )
    moon = get_body("moon", t, location=site)
    moonsep = moon.separation(target.transform_to(moon.frame)).deg
    moonalt = moon.transform_to(AltAz(obstime=t, location=site)).alt.deg
    steps = np.arange(-420, 421, 2)
    grid = t[:, None] + steps[None, :] * u.min
    with erfa_astrom.set(ErfaAstromInterpolator(20 * u.min)):
        frame = AltAz(obstime=grid, location=site, pressure=0 * u.hPa)
        alt = target.transform_to(frame).alt.deg
        sun = get_sun(grid).transform_to(frame).alt.deg
    mid = len(steps) // 2
    out = []
    for threshold, twilight in [(30, -15), (30, -18), (25, -12), (20, -12)]:
        for j, cycle in enumerate(n):
            if not "2027" <= stamp(t[j])[:4] <= "2030":
                continue
            ids = np.flatnonzero((alt[j] >= threshold) & (sun[j] <= twilight))
            base = dict(
                alt_cut=threshold,
                sun_cut=twilight,
                cycle=cycle,
                center_UTC=stamp(t[j]),
                center_Beijing=stamp(t[j] + 8 * u.hour),
                dt025_min=q[0, j],
                dt16_min=q[1, j],
                dt84_min=q[2, j],
                dt975_min=q[3, j],
                alt_mid=alt[j, mid],
                sun_mid=sun[j, mid],
                moon_sep=moonsep[j],
                moon_alt=moonalt[j],
            )
            vals = []
            for ii in np.split(ids, np.where(np.diff(ids) > 1)[0] + 1):
                if len(ii) < 2:
                    continue
                lo, hi = grid[j, ii[[0, -1]]]
                a, b = [
                    (e.tdb + e.light_travel_time(target)).jd - 2457000 for e in (lo, hi)
                ]
                x = tc[j] - half
                y = tc[j] + half
                portion = np.clip(
                    (np.minimum(b, y) - np.maximum(a, x)) / (2 * half), 0, 1
                )
                full = (x >= a) & (y <= b)
                edge = (x >= a + 1 / 48) & (y <= b - 1 / 48)
                vals.append(
                    dict(
                        start_UTC=stamp(lo),
                        end_UTC=stamp(hi),
                        start_Beijing=stamp(lo + 8 * u.hour),
                        end_Beijing=stamp(hi + 8 * u.hour),
                        p_center=np.mean((tc[j] >= a) & (tc[j] <= b)),
                        p_both_baselines=edge.mean(),
                        p_full=full.mean(),
                        p_any=(portion > 0).mean(),
                        mean_covered=portion.mean(),
                        p_half=(portion >= 0.5).mean(),
                        p_ingress=((x >= a) & (x <= b)).mean(),
                        p_egress=((y >= a) & (y <= b)).mean(),
                    )
                )
            out.append(
                {
                    **base,
                    **(
                        max(vals, key=lambda r: r["mean_covered"])
                        if vals
                        else dict(
                            p_center=0,
                            p_both_baselines=0,
                            p_full=0,
                            p_any=0,
                            mean_covered=0,
                            p_half=0,
                            p_ingress=0,
                            p_egress=0,
                        )
                    ),
                }
            )
    return pd.DataFrame(out)


def main(path):
    a = calculate(path)
    a.to_csv(D / "visibility.csv", index=False, float_format="%.9g")
    print(
        a.query("alt_cut==30 and sun_cut==-15 and p_any>0")
        .round(3)
        .to_string(index=False)
    )
    print(a.query("cycle in [44,45,47,68]").round(4).to_string(index=False))


if __name__ == "__main__":
    main(
        sys.argv[1]
        if len(sys.argv) > 1
        else D.parents[2] / "pair/results/posterior_B1.csv.gz"
    )
