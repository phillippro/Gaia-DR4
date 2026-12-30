"""Supplemental survey calendar with both astrometric nodes, for RV planning only."""

from calendar_ns import *
from astropy.coordinates import get_body_barycentric
import astropy.constants as const


def planning():
    grid = site.START + np.arange(731 * 288) / 288
    time = Time(grid, format="jd", scale="utc", location=site.SITE)
    with erfa_astrom.set(ErfaAstromInterpolator(1 * u.hour)):
        sun = (
            get_sun(time)
            .transform_to(AltAz(obstime=time, location=site.SITE, pressure=0 * u.hPa))
            .alt.deg
        )
        idx = np.flatnonzero(sun <= -15.05)
        t = time[idx]
        zen = SkyCoord(
            alt=np.full(len(idx), 90.0) * u.deg,
            az=np.zeros(len(idx)) * u.deg,
            frame="altaz",
            obstime=t,
            location=site.SITE,
        ).icrs.cartesian.xyz.value
        earth = (get_body_barycentric("earth", t).xyz / const.c).to_value(u.d)
        t0 = t.tdb.jd - 2457000
    strings = dates(grid[idx])
    d = cohort()
    records = []
    for r in d[d.active].itertuples():
        vec = SkyCoord(r.ra * u.deg, r.dec * u.deg).cartesian.xyz.value
        m = np.flatnonzero((vec @ zen) > np.sin(np.deg2rad(30.05)))
        if not len(m):
            continue
        x = trajectories(r)
        half = duration(x) / 2 + 1 / 48
        p, tc = x[:, 0], x[:, 1]
        for k in np.split(m, np.flatnonzero(np.diff(idx[m]) > 1) + 1):
            if len(k) < 14:
                continue
            ab = k[[0, -1]]
            a, b = t0[ab] + vec @ earth[:, ab]
            mid = (a + b) / 2
            dist = abs((tc - mid + p / 2) % p - p / 2)
            ok = dist + half <= (b - a) / 2
            if not ok.any():
                continue
            records.append(
                dict(
                    source_id=r.source_id,
                    origin=r.origin,
                    rv_catalog=r.rv,
                    start_CST=strings[k[0]],
                    end_CST=strings[k[-1]],
                    n_full=ok.sum(),
                    n_valid=r.n_valid,
                    p_full=ok.sum() / r.n_valid,
                    frac_node1=np.mean(x[ok, 7]),
                )
            )
    tab = pd.DataFrame(records).sort_values("p_full", ascending=False)
    tab.groupby(["source_id", "origin"]).head(5).to_csv(
        out / "catalogue_windows.csv", index=False, float_format="%.9g"
    )
    print(len(tab), tab.source_id.nunique())


if __name__ == "__main__":
    planning()
