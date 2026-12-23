"""Download RV inputs for these 34 positions. Run in a new directory containing rv_hosts.csv."""

import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import pyarrow.parquet as pq
import requests

SOURCES = pd.read_csv("rv_hosts.csv", dtype={"region": str})
assert SOURCES.source_id.nunique() == len(SOURCES) == 34


def request(url, params=None, byte_range=None, timeout=100):
    for n in range(3):
        try:
            rg = {"Range": "bytes=" + byte_range} if byte_range else {}
            with requests.get(
                url, params=params, headers=rg, stream=True, timeout=timeout
            ) as r:
                r.raise_for_status()
                if not byte_range:
                    return r.content
                assert r.status_code == 206
                span, size = (
                    r.headers["Content-Range"].removeprefix("bytes ").split("/")
                )
                if byte_range.startswith("-"):
                    assert int(span.split("-")[-1]) + 1 == int(size)
                else:
                    assert span == byte_range
                lo, hi = map(int, span.split("-"))
                content = r.content
                assert len(content) == hi - lo + 1
                return content, int(size)
        except (AssertionError, requests.RequestException, ValueError):
            if n == 2:
                raise
            time.sleep(2**n)


def fetch_region(item):
    region, rows = item
    target = Path("raw", region + ".csv")
    cohort = Path("control", region + ".parquet")
    controls = region in ("31211", "612")
    if target.exists() and (not controls or cohort.exists()):
        return
    url = (
        "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/"
        f"data/region={region}/sector_001/RvsEpochParametersSingle_{region}_001_001.parquet"
    )
    with TemporaryDirectory(dir=".") as scratch:
        # A sparse temporary file holds only the requested compressed column chunks.
        f = Path(scratch, "records.parquet")
        footer, size = request(url, byte_range="-524288")
        with f.open("wb") as h:
            h.write(b"PAR1")
            h.seek(size - len(footer))
            h.write(footer)
        pf = pq.ParquetFile(f)
        rg = pf.metadata.row_group(0)
        limits = rg.column(1).statistics
        assert rows.source_id.between(limits.min, limits.max, inclusive="neither").all()
        for k in range(1, pf.num_row_groups):
            other = pf.metadata.row_group(k).column(1).statistics
            assert not rows.source_id.between(other.min, other.max).any()
        indices = [1, 3, 4, 9, 10, 11, 12, 16, 20, 21, 22]
        names = [rg.column(i).path_in_schema for i in indices]
        assert names == [
            "source_id",
            "rv_validity_flag",
            "rv_invalid_reason",
            "emission_lines",
            "rv_assumed_sb2",
            "radial_velocity",
            "radial_velocity_error",
            "obs_time_rv",
            "rv_outlier_probability",
            "rv_outlier_condition",
            "outlier_status",
        ]

        def offset(idx):
            return (
                rg.column(idx).dictionary_page_offset or rg.column(idx).data_page_offset
            )

        pf.close()
        for a, b in [(1, 1), (3, 4), (9, 12), (16, 16), (20, 22)]:
            lo = offset(a)
            hi = offset(b) + rg.column(b).total_compressed_size
            content, actual = request(url, byte_range=f"{lo}-{hi - 1}")
            assert size == actual and len(content) == hi - lo
            with f.open("r+b") as h:
                h.seek(lo)
                h.write(content)
        pf = pq.ParquetFile(f)
        found = []
        peers = []
        for batch in pf.iter_batches(row_groups=[0], columns=names):
            g = batch.to_pandas()
            subset = g.loc[g.source_id.isin(rows.source_id)]
            if len(subset):
                found.append(subset)
            if controls:
                valid = (
                    g.rv_validity_flag
                    & ~g.emission_lines
                    & ~g.rv_assumed_sb2
                    & ~g.outlier_status.isin([1, 4, 5, 6, 9, 11, 13, 15])
                )
                if valid.any():
                    peers.append(g.loc[valid].copy())
        pf.close()
        x = pd.concat(found, ignore_index=True)
        assert set(x.source_id) == set(rows.source_id)
        x.to_csv(target, index=False)
        if controls:
            pd.concat(peers, ignore_index=True).to_parquet(cohort, index=False)
        print("RVS", region, len(x), flush=True)


def vizier(row):
    for dst, cat in [
        ("ground", "V/162"),
        ("south", "J/MNRAS/506/150/spect,III/283/ravedr6"),
    ]:
        file = Path(dst, str(row.source_id) + ".tsv")
        if file.exists():
            continue
        q = {
            "-source": cat,
            "-c": f"{row.ra:.7f} {row.dec:+.7f}",
            "-c.rs": "5",
            "-out.all": "1",
            "-out.add": "_r",
            "-out.max": 500,
        }
        b = request("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=q)
        assert (
            b"VizieR Astronomical Server" in b
            and b"#ERROR" not in b
            and b"overflow" not in b.lower()
        )
        file.write_bytes(b)
        time.sleep(0.7)


def sql(version, query, path):
    file = Path(path)
    if file.exists():
        return
    b = request(
        f"https://skyserver.sdss.org/dr{version}/SkyServerWS/SearchTools/SqlSearch",
        params={"cmd": query, "format": "csv"},
    )
    assert b.startswith(b"#Table1")
    file.write_bytes(b)


def surveys():
    for i in range(0, len(SOURCES), 10):
        rows = SOURCES.iloc[i : i + 10]
        query = "select v.* from apogeeVisit as v where " + " or ".join(
            f"(v.ra between {s.ra - 0.004:.6f} and {s.ra + 0.004:.6f} and v.dec between {s.dec - 0.002:.6f} and {s.dec + 0.002:.6f})"
            for s in rows.itertuples()
        )
        sql(17, query, f"ground/apogee{i}.csv")
    ids = ",".join(SOURCES.source_id.astype(str))
    for name, attr in [
        ("apogee", "jd,v_rad,v_rel,e_v_rel,valid,spectrum_flags,n_components"),
        ("boss", "tai_beg,tai_end,zwarning_flags,xcsao_v_rad,xcsao_e_v_rad,xcsao_rxc"),
    ]:
        cmd = (
            "select gaia_dr3_source_id,ra,dec,release,spectrum_pk,mjd,snr,"
            + attr
            + " from mwm_"
            + name
            + "_allvisit where gaia_dr3_source_id in ("
            + ids
            + ")"
        )
        sql(20, cmd, "sdss20_" + name + ".csv")
    tbl = Path("rvs_all.csv")
    if not tbl.exists():
        qry = "SELECT * FROM gaiadr4.all_source_rvs WHERE source_id IN (" + ids + ")"
        data = request(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(
                REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=qry, MAXREC=10000
            ),
            timeout=180,
        )
        assert b"radial_velocity_single_is_valid" in data
        tbl.write_bytes(data)


if __name__ == "__main__":
    for sub in ("ground", "south", "control", "raw"):
        Path(sub).mkdir(exist_ok=True)
    with ThreadPoolExecutor(2) as esa, ThreadPoolExecutor(2) as viz:
        jobs = [esa.submit(fetch_region, item) for item in SOURCES.groupby("region")]
        jobs.extend(viz.submit(vizier, row) for row in SOURCES.itertuples())
        surveys()
        for job in jobs:
            job.result()
