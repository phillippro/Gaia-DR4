"""Resolve DR4 neighbours and prepare AF transit means for the screening fit.
The same converter accepts an offline ESA VOTable or DataLink CSV.
"""
import argparse, csv, gzip, io, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.time import Time
from astropy.table import Table

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
DATA = "https://gea.esac.esa.int/data-server/data"


def unpack(data):
    if data[:2] == b"PK":
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            members = [
                i
                for i in z.namelist()
                if i.lower().endswith((".xml", ".csv", ".vot", ".csv.gz"))
            ]
            if len(members) != 1:
                raise ValueError("Expected a single data file")
            data = z.read(members[0])
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return data


def records(data):
    data = unpack(data)
    if data.lstrip().startswith(b"<"):
        return Table.read(io.BytesIO(data), format="votable")
    d = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    return [{k.lower(): v for k, v in row.items()} for row in d]


def vector(x, flag=False):
    if isinstance(x, str):
        x = x.strip().strip("[]{}").split(",")
    if flag:
        return np.array([str(i).strip().lower() in ("true", "t", "1") for i in x])
    return np.ma.asarray(x, dtype=float).filled(np.nan)


def transits(data, sid, parallax, floor=0.10):
    if not np.isfinite(parallax) or parallax <= 0 or floor < 0:
        raise ValueError("Invalid distance or floor")
    seen = set()
    out = []
    for r in records(data):
        if str(r["source_id"]) != str(sid):
            raise ValueError("Source mismatch")
        tr = str(r["transit_id"])
        if tr in seen:
            raise ValueError("Duplicate transit")
        seen.add(tr)
        cols = np.array(
            [
                vector(r[k])
                for k in [
                    "obs_time_tcb",
                    "scan_pos_angle",
                    "colour_factor_al",
                    "centroid_pos_al",
                    "centroid_pos_error_al",
                ]
            ]
        )
        ok = (
            vector(r["used_by_agis_al"], True)
            & np.isfinite(cols).all(axis=0)
            & (cols[-1] > 0)
        )
        if not ok.any():
            continue
        t, psi, col, y, s = cols[:, ok]
        psi = np.deg2rad(psi)
        jd = (t.mean() + float(r["obs_time_bary_corr"])) / 86400e9 + 2455197.5
        vals = [
            jd,
            np.sin(psi).mean(),
            np.cos(psi).mean(),
            float(r["parallax_factor_al"]),
            col.mean(),
            y.mean(),
            np.hypot(floor, np.linalg.norm(s) / len(s)),
            parallax,
        ]
        if np.isfinite(vals).all():
            out.append([str(sid), tr, len(t)] + vals)
    if not out:
        raise ValueError("No valid AF transits")
    d = pd.DataFrame(
        out,
        columns="source_id transit_id n_ccd jd_tdb east north pf colour al_mas err_mas parallax_mas".split(),
    )
    d.jd_tdb = Time(d.jd_tdb.to_numpy(), scale="tcb", format="jd").tdb.jd
    return d.sort_values("jd_tdb")


def get(url, **params):
    response = requests.get(url, params=params, timeout=(12, 120))
    response.raise_for_status()
    return response.content


def resolve(ids):
    ids = [str(int(x)) for x in ids]
    q = (
        """SELECT x.dr3_source_id,x.source_id,x.angular_distance,x.probable_match,g.parallax
    FROM gaiadr4.dr3_neighbourhood AS x JOIN gaiadr4.gaia_source AS g ON g.source_id=x.source_id
    WHERE x.dr3_source_id IN ("""
        + ",".join(ids)
        + ")"
    )
    b = get(TAP, REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)
    return pd.DataFrame(records(b))


def match(r, neighbours):
    candidates = neighbours[
        (neighbours.dr3_source_id.astype(str) == r["dr3"])
        & neighbours.probable_match.astype(str).str.lower().isin(["true", "1", "t"])
    ]
    if len(candidates) != 1:
        raise ValueError("Missing or ambiguous probable match")
    m = candidates.iloc[0]
    sid = str(int(m.source_id))
    if r["dr4"] and sid != r["dr4"]:
        raise ValueError("ID disagrees with inventory")
    return sid, float(m.parallax)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("directory", type=Path)
    p.add_argument(
        "--neighbours", type=Path, help="TAP table with IDs as decimal integers"
    )
    p.add_argument("--offline", action="store_true")
    p.add_argument(
        "--floor", type=float, default=0.1, help="illustrative per-transit floor in mas"
    )
    p.add_argument("--coverage", default="coverage.csv")
    a = p.parse_args()
    root = a.directory
    raw = root / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    hosts = pd.read_csv(a.coverage, dtype=str, keep_default_na=False)
    path = a.neighbours or root / "neighbours.csv"
    if path.is_file():
        n = pd.read_csv(path, dtype=str)
    elif a.offline or a.neighbours:
        raise FileNotFoundError(path)
    else:
        n = resolve(hosts.dr3)
        n.to_csv(path, index=False)
    results = []
    for r in hosts.to_dict("records"):
        r["epoch_status"] = ""
        try:
            sid, plx = match(r, n)
            r.update(dr4=sid, dr4_source="unique DR4 neighbour")
            cache = next(
                (
                    raw / (sid + ext)
                    for ext in [".xml", ".csv", ".zip", ".dat"]
                    if (raw / (sid + ext)).exists()
                ),
                None,
            )
            if cache:
                b = cache.read_bytes()
            elif a.offline:
                raise FileNotFoundError("No local epoch file")
            else:
                b = get(
                    DATA,
                    ID="Gaia DR4 " + sid,
                    RETRIEVAL_TYPE="EPOCH_ASTROMETRY",
                    FORMAT="csv",
                    DATA_STRUCTURE="DATAMODEL_STANDARD",
                    RELEASE="Gaia DR4",
                )
            d = transits(b, sid, plx, a.floor)
            if cache is None:
                (raw / (sid + ".dat")).write_bytes(b)
            if len(d) < 12:
                raise ValueError("Fewer than 12 accepted transits")
            d.to_csv(root / (sid + ".csv"), index=False)
            r["epoch_status"] = "ready"
        except (
            ValueError,
            KeyError,
            OSError,
            requests.RequestException,
            zipfile.BadZipFile,
        ) as exc:
            r["epoch_status"] = str(exc)[:160]
        print(r["host"], r["epoch_status"], flush=True)
        results.append(r)
        pd.DataFrame(results).to_csv(root / "resolved.csv", index=False)
    if any(x["epoch_status"] != "ready" for x in results):
        raise SystemExit("Incomplete. Review resolved.csv before fitting.")


if __name__ == "__main__":
    main()
