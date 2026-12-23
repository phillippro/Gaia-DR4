"""Search exposures near TIC 63082902 in the MAST, ESA Hubble and NASA Swift archives.
Run without arguments to rebuild from the included compact snapshots.
"""

from pathlib import Path
import argparse, gzip, io, math
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import requests

HERE = Path(__file__).resolve().parent
PAIR = HERE.parents[2]
SNAP = HERE / "snapshots"
MAST = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
HST = "https://hst.esac.esa.int/tap-server/tap/sync"
SWIFT = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
RA, DEC = 117.99048135, 18.12637642
COORD = SkyCoord(RA, DEC, unit="deg")
SWIFTBOX = "ra between 116.9 and 119.1 and dec between 17.1 and 19.2"
POINT = "1=CONTAINS(POINT('ICRS',117.99048135,18.12637642),s_region)"
NEAR = "1=INTERSECTS(CIRCLE('ICRS',117.99048135,18.12637642,0.001389),s_region)"
JOBS = {
    tag: (
        MAST,
        f"select * from ivoa.obscore WHERE obs_collection='{name}' and s_ra between 117 and 119 and s_dec between 17.1 and 19.2",
    )
    for tag, name in [("mastg", "GALEX"), ("masth", "HST"), ("mastswift", "SWIFT")]
}
JOBS.update(
    euro=(HST, "select * from ivoa.obscore WHERE " + POINT),
    hst5=(HST, "SELECT * FROM ivoa.obscore WHERE " + NEAR),
    swiftmas=(SWIFT, "select top 1000 * from swiftmastr where " + SWIFTBOX),
    swimo=(SWIFT, "select top 1000 * from swiftuvlog where " + SWIFTBOX),
)


def read_bytes(key, service, query):
    fmt = "votable" if service == SWIFT else "csv"
    r = requests.get(
        service,
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=query),
        timeout=120,
    )
    r.raise_for_status()
    raw = r.content
    if b'value="ERROR"' in raw[:2000] or b'value="OVERFLOW"' in raw:
        raise ValueError(key)
    if service == SWIFT:
        raw = (
            Table.read(io.BytesIO(raw), format="votable")
            .to_pandas()
            .to_csv(index=False)
            .encode()
        )
    if not raw or b"<html" in raw[:600].lower():
        raise ValueError(key)
    return raw


def save_tap(cached=None):
    SNAP.mkdir(exist_ok=True)
    for key, (service, query) in JOBS.items():
        raw = (
            (cached / (key + ".csv")).read_bytes()
            if cached is not None
            else read_bytes(key, service, query)
        )
        df = pd.read_csv(
            io.BytesIO(raw), dtype={"obs_id": str, "obsid": str, "orig_obsid": str}
        )
        if key in ("swimo", "swiftmas") and len(df) >= 1000:
            raise ValueError("potential truncation")
        if service in (MAST, HST):
            cols = "obs_id target_name instrument_name s_ra s_dec s_region t_min t_max t_exptime em_min em_max".split()
            if key == "mastg":
                cols.append("access_url")
        elif key == "swimo":
            cols = "obsid name ra dec start_time stop_time filter exposure window_size extname filename".split()
        else:
            cols = "orig_obsid name ra dec start_time stop_time uvot_exposure".split()
        df = df[cols]
        df.to_csv(
            SNAP / (key + ".csv.gz"),
            index=False,
            compression=dict(method="gzip", mtime=0),
        )


def get_header(url):
    for _ in range(3):
        for addr in (
            url,
            url.replace(
                "https://galex.stsci.edu/data/",
                "https://archive.stsci.edu/missions/galex/",
            ),
        ):
            try:
                with requests.get(
                    addr, headers={"Range": "bytes=0-31999"}, stream=True, timeout=50
                ) as r:
                    r.raise_for_status()
                    return fits.Header.fromfile(gzip.GzipFile(fileobj=r.raw))
            except (requests.RequestException, OSError, EOFError):
                continue
    raise RuntimeError(url)


def visits(df):
    return df[
        (df.sep_deg < 0.65)
        & df.access_url.str.contains("00-visits")
        & df.access_url.str.endswith(("-nd-int.fits.gz", "-fd-int.fits.gz"))
    ].drop_duplicates("access_url")


def header_table(df, cached=None):
    records = []
    for row in visits(df).itertuples():
        url = row.access_url.replace("http://", "https://")
        band = "fd" if "-fd-int." in url else "nd"
        h = (
            fits.Header.fromtextfile(cached / f"{row.obs_id}-{band}.hdr")
            if cached is not None
            else get_header(url)
        )
        records.append(
            dict(
                obs_id=row.obs_id,
                band=band,
                **{
                    s: h[s]
                    for s in [
                        "OBS-DATE",
                        "TIME-OBS",
                        "EXPSTART",
                        "EXPEND",
                        "EXPTIME",
                        "CRVAL1",
                        "CRVAL2",
                        "NAXIS1",
                        "NAXIS2",
                        "CDELT1",
                        "CDELT2",
                    ]
                },
                source=url,
            )
        )
    pd.DataFrame(records).sort_values(["EXPSTART", "band"]).to_csv(
        SNAP / "headers.csv", index=False
    )


def exposure_table(df):
    h = pd.read_csv(SNAP / "headers.csv", dtype={"obs_id": str}).set_index("source")
    d = pd.read_csv(PAIR / "uv3/63082902_galex_match.csv")
    records = []
    for row in visits(df).itertuples():
        url = row.access_url.replace("http://", "https://")
        b = h.loc[url]
        filt = "fuv" if b.band == "fd" else "nuv"
        # The rounded calendar date/time agrees with EXPSTART interpreted as Unix time.
        start = Time(b.EXPSTART, format="unix", scale="utc")
        end = Time(b.EXPEND, format="unix", scale="utc")
        assert abs((start - Time(b["OBS-DATE"] + "T" + b["TIME-OBS"])).sec) < 1
        assert abs(start.mjd - row.t_min) < 1 / 86400
        assert np.isclose(b.EXPTIME, row.t_exptime, atol=0.02)
        assert end.unix - start.unix + 0.02 >= b.EXPTIME
        det = d[(abs(d.mjd - row.t_min) < 1 / 86400) & (d.sep_arcsec < 2)]
        assert len(det) == 1, (
            "refresh ../../.. / uv3 / galex.py and verify the nearest match"
        )
        s = det.iloc[0]
        records.append(
            dict(
                mission="GALEX",
                band=filt.upper(),
                obs_id=row.obs_id,
                start_mjd_utc=start.mjd,
                end_mjd_utc=end.mjd,
                exptime_s=b.EXPTIME,
                ra_deg=row.s_ra,
                dec_deg=row.s_dec,
                sep_deg=row.sep_deg,
                artifact=int(s[filt + "_artifact"]),
                flux_ujy=s[filt + "_flux"],
                fluxerr_ujy=s[filt + "_fluxerr"],
                start_utc=start.isot,
                end_utc=end.isot,
                source_sep_arcsec=s.sep_arcsec,
                field=row.target_name,
                archive_url=url,
            )
        )
    tab = pd.DataFrame(records).sort_values(["start_mjd_utc", "band"])
    tab.to_csv(HERE / "exposures.csv", index=False, float_format="%.12f")
    print(
        tab[
            ["obs_id", "band", "start_utc", "end_utc", "exptime_s", "artifact"]
        ].to_string(index=False)
    )


def catalog(key):
    df = pd.read_csv(
        SNAP / (key + ".csv.gz"), dtype={"obs_id": str, "obsid": str, "orig_obsid": str}
    )
    ra, dec = ("ra", "dec") if key in ("swimo", "swiftmas") else ("s_ra", "s_dec")
    df["sep_deg"] = COORD.separation(SkyCoord(df[ra], df[dec], unit="deg")).deg
    return df


def clear_arcmin(s):
    """Signed clearance to the closest point in a footprint. Positive values are outside."""
    if s.startswith("CIRCLE"):
        lon, lat, rad = map(float, s.split()[-3:])
        return 60 * (COORD.separation(SkyCoord(lon, lat, unit="deg")).deg - rad)
    assert s.startswith("POLYGON")
    a0, d0 = np.radians([RA, DEC])
    dists = []
    for body in s.split("POLYGON")[1:]:
        lon, lat = np.radians(np.asarray(body.split(), dtype=float).reshape(-1, 2)).T
        dra = lon - a0
        z = np.sin(lat) * np.sin(d0) + np.cos(lat) * np.cos(d0) * np.cos(dra)
        assert np.all(z > 0)
        x = np.cos(lat) * np.sin(dra) / z
        y = (np.cos(d0) * np.sin(lat) - np.sin(d0) * np.cos(lat) * np.cos(dra)) / z
        corners = np.c_[x, y]
        r = np.roll(corners, -1, axis=0)
        edge = r - corners
        along = np.clip(
            -np.sum(edge * corners, axis=1)
            / np.maximum(1.0e-28, np.sum(edge**2, axis=1)),
            0.0,
            1.0,
        )
        sep = np.min(np.linalg.norm(corners + along[:, None] * edge, axis=1))
        sel = (y > 0) != (r[:, 1] > 0)
        cross = x[sel] - edge[sel, 0] * y[sel] / edge[sel, 1]
        inside = np.count_nonzero(cross > 0) % 2
        dists.append((-1 if inside else 1) * np.degrees(np.arctan(sep)) * 60.0)
    return min(dists)


def report(refresh=False):
    if refresh:
        save_tap()
    summary = []
    for key, (api, query) in JOBS.items():
        d = catalog(key)
        idkey = {"swiftmas": "orig_obsid", "swimo": "obsid"}.get(key, "obs_id")
        d = d.sort_values(["sep_deg", idkey])
        if key.startswith("mast"):
            edges = {s: clear_arcmin(s) for s in d.s_region.unique()}
            d["edge_arcmin"] = d.s_region.map(edges)
        elif key.startswith("swi"):
            d["edge_arcmin"] = 60 * d.sep_deg - 17.0 / math.sqrt(2.0)
        else:
            d["edge_arcmin"] = np.nan
        if key == "mastg":
            if refresh:
                header_table(d)
            exposure_table(d)
        if len(d):
            matches = d.edge_arcmin <= 5.0 / 60
            n = int(d.loc[matches, idkey].nunique())
            sid = d.iloc[0][idkey]
            if key != "mastg" and n:
                raise ValueError("New potential hit: inspect " + key)
        else:
            n = 0
            sid = None
        summary.append(
            dict(
                archive=key,
                rows=len(d),
                n_unique_ids=d[idkey].nunique(),
                min_center_arcmin=d.sep_deg.min() * 60,
                min_outside_arcmin=d.edge_arcmin.min(),
                n_ids_within_5arcsec=n,
                nearest_id=sid,
                endpoint=api,
                adql=query,
            )
        )
    tab = pd.DataFrame(summary)
    tab.to_csv(HERE / "queries.csv", index=False, float_format="%.9g")
    print(tab.iloc[:, :7].to_string(index=False))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--refresh",
        action="store_true",
        help="Query live archives and replace the compact snapshots. A new release may change the results.",
    )
    report(cli.parse_args().refresh)
