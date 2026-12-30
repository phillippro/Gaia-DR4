"""TIC 52869343. Coordinates from https://lco.global/observatory/sites/ ."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun, get_body
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
T = SkyCoord(102.073642 * u.deg, -33.017858 * u.deg)
D = Path(__file__).resolve().parent
sites = {
    "COJ": (149 + 4 / 60 + 15.6 / 3600, -(31 + 16 / 60 + 23.88 / 3600), 1116),
    "CPT": (20 + 48 / 60 + 36 / 3600, -(32 + 22 / 60 + 48 / 3600), 1760),
    "LSC": (-(70 + 48 / 60 + 17.28 / 3600), -(30 + 10 / 60 + 2.64 / 3600), 2198),
}


def stamp(q):
    return str((q + 0.1 * u.s).utc.isot).replace("T", " ")[:16]


def main(source):
    d = pd.read_csv(source)
    assert len(d) == 1600 and (d.b < 1).all()
    cycles = np.arange(40, 94)
    tc = d.tc.values + cycles[:, None] * d.P.values
    med = np.median(tc, axis=1)
    ok = (med >= Time("2027-01-01").jd - 2457000) & (
        med < Time("2029-01-01").jd - 2457000
    )
    tc = tc[ok]
    cycles = cycles[ok]
    med = med[ok]
    half = (d.D_h.values / 2 + 0.5) / 24
    rows = []
    for site, (lon, lat, h) in sites.items():
        loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
        center = Time(med + 2457000, format="jd", scale="tdb", location=loc)
        t = center
        for _ in range(3):
            t = center - t.light_travel_time(T)
        origin = np.floor((t.utc.jd - 2400000.5) * 1440 + 0.5) / 1440 + 2400000.5
        origin = Time(origin, format="jd", scale="utc", location=loc)
        moon = get_body("moon", origin, location=loc)
        sep = moon.separation(T.transform_to(moon.frame)).deg
        moalt = moon.transform_to(AltAz(obstime=origin, location=loc)).alt.deg
        steps = np.arange(-75, 76) * 5
        grid = origin[:, None] + steps[None, :] * u.min
        frame = AltAz(obstime=grid, location=loc, pressure=0 * u.hPa)
        al = T.transform_to(frame).alt.deg
        sun = get_sun(grid).transform_to(frame).alt.deg
        bjd = (grid.tdb + grid.light_travel_time(T)).jd - 2457000
        for k, cycle in enumerate(cycles):
            ok = (al[k] >= 30.1) & (sun[k] <= -15.1)
            i = np.flatnonzero(ok)
            if not ok[len(steps) // 2]:
                continue
            ids = next(
                a
                for a in np.split(i, np.flatnonzero(np.diff(i) > 1) + 1)
                if len(steps) // 2 in a
            )
            edges = bjd[k, ids]
            starts = np.searchsorted(edges, tc[k] - half, side="right") - 1
            ends = np.searchsorted(edges, tc[k] + half, side="left")
            viable = (starts >= 0) & (ends < len(ids))
            if not viable.any():
                continue
            hist = np.zeros((len(ids), len(ids)))
            np.add.at(hist, (starts[viable], ends[viable]), 1)
            cover = hist[::-1].cumsum(0)[::-1].cumsum(1) / len(d)
            a, c = np.where(cover >= min(0.95, cover.max()) - 1e-12)
            j = np.argmin((c - a) - 0.5 * cover[a, c])
            i0, i1 = ids[a[j]], ids[c[j]]
            take = grid[k, [i0, i1]]
            actual = (
                (tc[k] - half >= bjd[k, i0]) & (tc[k] + half <= bjd[k, i1])
            ).mean()
            assert abs(actual - cover[a[j], c[j]]) < 1e-8
            rows.append(
                dict(
                    site=site,
                    cycle=cycle,
                    center_UTC=stamp(origin[k]),
                    start_UTC=stamp(take[0]),
                    end_UTC=stamp(take[1]),
                    start_Beijing=stamp(take[0] + 8 * u.hour),
                    end_Beijing=stamp(take[1] + 8 * u.hour),
                    hours=(i1 - i0) * 5 / 60,
                    p_block_given_B1=actual,
                    p_night_given_B1=viable.mean(),
                    min_alt=al[k, i0 : i1 + 1].min(),
                    max_sun=sun[k, i0 : i1 + 1].max(),
                    moon_sep=sep[k],
                    moon_alt=moalt[k],
                    center_BJD_TDB=med[k] + 2457000,
                )
            )
    table = pd.DataFrame(rows).sort_values("center_UTC")
    table.to_csv(D / "southern.csv", index=False, float_format="%.12g")
    print(table.round(3).to_string(index=False))


if __name__ == "__main__":
    main(
        sys.argv[1]
        if len(sys.argv) > 1
        else D.parents[2] / "pair/results/posterior_B1.csv.gz"
    )
