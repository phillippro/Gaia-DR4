"""Enumerate continuous Lenghu intervals for the local joint solutions.
A night is defined as a connected interval with target altitude >=30 deg and Sun <=-15 deg.
Conservative 5 min grid, Earth orbit and UT included. No gap or weather model.
"""

from refit import *
from tic import schedule as site
from astropy.coordinates import SkyCoord, AltAz, get_sun
from astropy import units as u
from astropy.time import Time
from astropy.coordinates.erfa_astrom import erfa_astrom, ErfaAstromInterpolator


def dates(x):
    return np.array(
        [
            s[:16].replace("T", " ")
            for s in Time(x + 8 / 24 + 0.5 / 86400, format="jd", scale="utc").isot
        ]
    )


def observe():
    grid = site.START + np.arange(731 * 288) / 288
    t = Time(grid, format="jd", scale="utc", location=site.SITE)
    with erfa_astrom.set(ErfaAstromInterpolator(1 * u.hour)):
        sun = (
            get_sun(t)
            .transform_to(AltAz(obstime=t, location=site.SITE, pressure=0 * u.hPa))
            .alt.deg
        )
    j = np.flatnonzero(sun <= -15)
    fits = pd.read_csv(out / "epoch_fit.csv")
    cat = cohort()
    rows = []
    coverage = []
    for r in fits[fits.p_cross > 0].itertuples():
        sid = r.source_id
        e = cat[cat.source_id == sid].iloc[0]
        coord = SkyCoord(e.ra * u.deg, e.dec * u.deg)
        with erfa_astrom.set(ErfaAstromInterpolator(1 * u.hour)):
            alt = coord.transform_to(
                AltAz(obstime=t[j], location=site.SITE, pressure=0 * u.hPa)
            ).alt.deg
        ii = j[alt >= 30]
        z = np.load(tmp / f"{sid}.npz")
        x, n = z["x"], int(z["n"])
        mark = dict(
            source_id=sid,
            ra=e.ra,
            dec=e.dec,
            G=e.g,
            max_alt_deg=90 - abs(e.dec - 38.6068),
            peak_ppm=r.peak_ppm,
            p_cross=r.p_cross,
            flag=(
                "TIC_use_dedicated"
                if sid == TIC
                else "luminous" if sid == 2444717551210583296 else "conditional"
            ),
        )
        windows = []
        if len(ii):
            for k in np.split(ii, np.flatnonzero(np.diff(ii) > 1) + 1):
                if len(k) > 13:
                    windows.append([grid[k[0]], grid[k[-1]]])
        if windows:
            zt = Time(
                np.array(windows).ravel(), format="jd", scale="utc", location=site.SITE
            )
            bounds = ((zt.tdb + zt.light_travel_time(coord)).jd - 2457000).reshape(
                -1, 2
            )
            starts, ends = dates(np.array(windows).ravel()).reshape(-1, 2).T
            P = x[:, 0]
            tc = x[:, 1]
            half = duration(x) / 2 + 1 / 48
            if len(x) > 0:
                for i, (a, b) in enumerate(bounds):
                    mid = (a + b) / 2
                    dt = (tc - mid + P / 2) % P - P / 2
                    good = abs(dt) + half <= (b - a) / 2
                    if not good.any():
                        continue
                    rows.append(
                        dict(
                            **mark,
                            start_CST=starts[i],
                            end_CST=ends[i],
                            n_draw=n,
                            n_full=good.sum(),
                            p_full=good.sum() / n,
                            p_full_given_cross=good.mean(),
                        )
                    )
        coverage.append(
            dict(
                **mark,
                n_windows=len(windows),
                n_hit_nights=sum(v["source_id"] == sid for v in rows),
            )
        )
    df = pd.DataFrame(rows).sort_values("p_full", ascending=False)
    df.to_csv(out / "lenghu.csv", index=False, float_format="%.10g")
    pd.DataFrame(coverage).to_csv(
        out / "visibility.csv", index=False, float_format="%.10g"
    )
    print(
        df[df.flag == "conditional"]
        .groupby("source_id")
        .head(2)
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    observe()
