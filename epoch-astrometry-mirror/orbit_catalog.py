"""Gaia DR4 NSS and OpenOrbit v2.4. Only the administrator's CLI uses HTTPS.
The web path does exact-ID lookups against local, atomically published snapshots.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import tempfile
import time
from contextlib import closing
from functools import lru_cache
from pathlib import Path

import numpy as np
import requests

import dr4_mirror as mirror

HERE = Path(__file__).resolve().parent
PILOT = HERE / "pilot_801032" / "orbits_801032.json"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
BOX = "https://caltech.app.box.com/index.php?rm=box_download_shared_file&shared_name=m90be6hpsjypknrwswkfvw2npiqfotc3&file_id=f_2663043674393"
TOTAL = 5214430080
NROWS = 4141690
WIDTH = 1259
START = 40320
HEADER_SHA = "0f5b16ff8f4969730b78f63508da082b77ffbd1d39e1449a2231a5c1a90a6b31"
FILE_SHA = "c57891ee4b803721f54d1a0fa8320c663c01aaa30d0c72f3e0c9ec40a1b8ade8"
# FITS BINTABLE, HDU 1. The complete header must match before using these offsets.
OO_DTYPE = np.dtype(
    dict(
        names=[
            "source_id",
            "flag_bits",
            "period_days",
            "sigma_period_days",
            "eccentricity",
            "sigma_eccentricity",
            "a0_mas",
            "sigma_a0_mas",
            "inclination_deg",
            "sigma_inclination_deg",
        ],
        formats=[">i8", ">i2", ">f8", ">f8", ">f8", ">f4", ">f8", ">f4", ">f4", ">f4"],
        offsets=[0, 37, 106, 114, 122, 130, 194, 202, 210, 214],
        itemsize=WIDTH,
    )
)
PARAM = ("period_d", "ecc", "a_mas", "i_deg")
NAMES = ("period", "eccentricity", "semi_major_axis", "inclination")
OO_NAMES = ("period_days", "eccentricity", "a0_mas", "inclination_deg")
PRIMARY = (
    "AstroSpectroSB1",
    "AstroSpectroSB2",
    "Orbital",
    "OrbitalPoorlyConstrained",
)
FORMAT = "DR4-NSS-OpenOrbit-2.4-v1"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def finite(x):
    if x is None or x == "":
        return None
    v = float(x)
    return v if math.isfinite(v) else None


def record(row, oo=False):
    names = OO_NAMES if oo else NAMES
    out = dict(zip(PARAM, [finite(row[n]) for n in names]))
    out["sigma"] = [finite(row["sigma_" + n if oo else n + "_error"]) for n in names]
    if oo:
        out["flag_bits"] = int(row["flag_bits"])
    else:
        out["type"] = row["solution_type"]
        out["significance"] = finite(row["significance"])
    for k, lo, hi in zip(PARAM, (0, 0, 0, 0), (math.inf, 1, math.inf, 180)):
        v = out[k]
        if v is not None and (
            not lo <= v <= hi
            or (v == 0 and k in ("period_d", "a_mas"))
            or (k == "ecc" and v == 1)
        ):
            out[k] = None
    return out


def assemble(region, lo, hi, main, supp, oo, meta):
    data = {}
    for cat, table in (("main", main), ("supp", supp), ("oo", oo)):
        for row in table:
            sid = mirror.parse_id(row["source_id"])
            if not lo <= sid <= hi:
                continue
            rec = record(row, cat == "oo")
            entry = data.setdefault(str(sid), {})
            if cat == "oo":
                require("oo" not in entry, "Duplicate OpenOrbit ID")
                entry["oo"] = rec
            else:
                entry.setdefault(cat, []).append(rec)
    return dict(
        format=FORMAT,
        region=region,
        lo=str(lo),
        hi=str(hi),
        provenance=meta,
        records=data,
    )


def resolve(entry):
    # Never break a tie by proximity to our fit. Keep lower-priority rows for inspection.
    others = []
    main = None
    ambiguous = False
    for table in ("supp", "main"):
        rows = entry.get(table, [])
        valid = [
            r for r in rows if r["type"] in PRIMARY and r["period_d"] and r["a_mas"]
        ]
        if not main and not ambiguous and valid:
            if len(valid) == 1:
                main = valid[0]
            else:
                ambiguous = True
        for r in rows:
            if r is not main:
                others.append(dict(r, table=table))
    return dict(
        nss=None
        if not main
        else dict(main, table="supp" if main in entry.get("supp", []) else "main"),
        oo=entry.get("oo"),
        other=others,
        ambiguous=ambiguous,
    )


def diff(fit, ref):
    if not fit or not ref:
        return None
    out = {}
    for k in PARAM:
        x, y = fit.get(k), ref.get(k)
        out[k] = (
            None
            if x is None or y is None
            else (100 * (x / y - 1) if k in ("period_d", "a_mas") else x - y)
        )
    return out


def match(snapshot, sid):
    key = mirror.parse_id(sid)
    if not snapshot or not int(snapshot["lo"]) <= key <= int(snapshot["hi"]):
        return {"status": "uncovered"}
    return dict(
        status="covered",
        date=snapshot["provenance"]["date"],
        **resolve(snapshot["records"].get(str(key), {})),
    )


@lru_cache(maxsize=5)
def load(path, region, stamp):
    data = json.loads(path.read_text(encoding="utf8"))
    require(
        data["format"] == FORMAT and data["region"] == region,
        "Unexpected orbit snapshot",
    )
    return data


def compare(root, region, sid, fit):
    path = Path(root) / "catalogs" / ("orbits_" + region + ".json")
    try:
        if not path.exists() and region == "801032":
            path = PILOT
        if not path.is_file():
            return {"status": "uncovered"}
        result = match(load(path, region, mirror.stamp(path)), sid)
        for key in ("nss", "oo"):
            result[key + "_diff"] = diff(fit, result.get(key))
        result["oo_vs_nss"] = diff(result.get("oo"), result.get("nss"))
        return result
    except (OSError, ValueError, TypeError, KeyError, IndexError, ZeroDivisionError):
        return {"status": "error"}


def retry(call):
    for n in range(5):
        try:
            return call()
        except (requests.RequestException, ValueError) as exc:
            if n == 4:
                raise RuntimeError(
                    "Catalogue retrieval failed. Check provider availability or version."
                ) from exc
            time.sleep(2 ** (n + 1))


def tap(lo, hi, supp=False):
    table = "gaiadr4.nss_two_body_orbit" + ("_supp" if supp else "")
    fields = [
        "source_id",
        "solution_type",
        "significance",
        *NAMES,
        *(n + "_error" for n in NAMES),
    ]
    q = f"SELECT TOP 50001 {','.join(fields)} FROM {table} WHERE source_id BETWEEN {lo} AND {hi}"

    def read():
        resp = requests.get(
            TAP,
            params=dict(
                REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=50001, QUERY=q
            ),
            timeout=(20, 150),
        )
        resp.raise_for_status()
        require(resp.content.endswith(b"\n"), "Incomplete TAP result")
        reader = csv.DictReader(io.StringIO(resp.content.decode("utf-8-sig")))
        require(reader.fieldnames == fields, "TAP column mismatch")
        rows = list(reader)
        require(
            all(
                None not in r
                and None not in r.values()
                and lo <= mirror.parse_id(r["source_id"]) <= hi
                for r in rows
            ),
            "Incomplete NSS response",
        )
        return rows, [dict(query=q, rows=len(rows), sha256=digest(resp.content))]

    rows, meta = retry(read)
    if len(rows) >= 50000:
        require(lo < hi, "TAP row cap")
        mid = (lo + hi) // 2
        a, am = tap(lo, mid, supp)
        b, bm = tap(mid + 1, hi, supp)
        return a + b, am + bm
    return rows, meta


class OpenOrbit:
    def __init__(self, local=None):
        self.link = BOX
        self.local = local
        if local:
            require(
                local.stat().st_size == TOTAL, "Expected original OpenOrbit v2.4 FITS"
            )
            with local.open("rb") as f:
                sha = hashlib.sha256()
                for buf in iter(lambda: f.read(2**20), b""):
                    sha.update(buf)
                require(sha.hexdigest() == FILE_SHA, "OpenOrbit FITS checksum mismatch")
        require(digest(self.read(0, START)) == HEADER_SHA, "OpenOrbit header changed")

    def read(self, start, end):
        if self.local:
            with self.local.open("rb") as h:
                h.seek(start)
                b = h.read(end - start)
                require(len(b) == end - start, "Short FITS read")
                return b

        def one():
            try:
                with requests.get(
                    self.link,
                    stream=True,
                    timeout=(20, 100),
                    headers={
                        "Range": f"bytes={start}-{end - 1}",
                        "Accept-Encoding": "identity",
                    },
                ) as r:
                    require(
                        r.status_code == 206
                        and r.headers.get("Content-Range")
                        == f"bytes {start}-{end - 1}/{TOTAL}",
                        "Invalid FITS range",
                    )
                    data = r.content
                    require(len(data) == end - start, "Short FITS response")
                    self.link = r.url
                    return data
            except (requests.RequestException, ValueError):
                self.link = BOX
                raise

        return retry(one)

    @lru_cache(maxsize=512)
    def sid(self, row):
        off = START + row * WIDTH
        return int.from_bytes(self.read(off, off + 8), "big")

    def interval(self, lo, hi):
        left, right = 0, NROWS
        while right - left > 1800:
            k = (left + right) // 2
            if self.sid(k) < lo:
                left = k
            else:
                right = k + 1
        parts = []
        pos = left
        while True:
            end = min(NROWS, max(right, pos + 2048))
            parts.append(self.read(START + pos * WIDTH, START + end * WIDTH))
            if (
                end == NROWS
                or int.from_bytes(parts[-1][-WIDTH : -WIDTH + 8], "big") > hi
            ):
                break
            pos = end
        raw = b"".join(parts)
        arr = np.frombuffer(raw, dtype=OO_DTYPE)
        ids = arr["source_id"]
        require(
            (left == 0 or ids[0] < lo)
            and (end == NROWS or ids[-1] > hi)
            and np.all(ids[1:] > ids[:-1]),
            "OpenOrbit coverage check failed",
        )
        return arr[(ids >= lo) & (ids <= hi)], dict(
            rows_half_open=[left, end],
            sha256=digest(raw),
            header_sha256=HEADER_SHA,
            first_id=str(ids[0]),
            last_id=str(ids[-1]),
        )


def publish(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(
            "w", dir=path.parent, delete=False, encoding="utf8"
        ) as f:
            tmp = Path(f.name)
            json.dump(data, f, allow_nan=False, separators=(",", ":"))
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    finally:
        if tmp:
            tmp.unlink(missing_ok=True)


def bounds(root, region):
    require(re.fullmatch("[0-9AB][0-3]{2,6}", region), "Invalid region")
    with closing(mirror.db_read(mirror.dbpath(root, region))) as db:
        require(mirror.load_meta(db)["region"] == region, "Wrong index")
        lo, hi = db.execute("SELECT min(sid),max(sid) FROM spans").fetchone()
    return mirror.parse_id(lo), mirror.parse_id(hi)


def refresh(root, region, provider):
    lo, hi = bounds(root, region)
    main, m1 = tap(lo, hi)
    supp, m2 = tap(lo, hi, True)
    oo, oo_meta = provider.interval(lo, hi)
    meta = dict(
        date=time.strftime("%Y-%m-%d", time.gmtime()), nss=m1 + m2, openorbit=oo_meta
    )
    data = assemble(region, lo, hi, main, supp, oo, meta)
    target = root / "catalogs" / ("orbits_" + region + ".json")
    publish(target, data)
    print(region, len(main), len(supp), len(oo), target, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--region", nargs="+")
    mode.add_argument("--all-indexed", action="store_true")
    p.add_argument(
        "--openorbit",
        type=Path,
        help="Checksum-verified full v2.4 FITS instead of HTTP ranges",
    )
    p.add_argument("--refresh", action="store_true")
    a = p.parse_args()
    root = a.root.expanduser().resolve()
    regions = a.region or sorted(f.stem for f in (root / "index").glob("*.sqlite"))
    require(regions, "No indexed regions")
    provider = None
    for r in regions:
        lo, hi = bounds(root, r)
        dest = root / "catalogs" / ("orbits_" + r + ".json")
        if dest.is_file() and not a.refresh:
            d = load(dest, r, mirror.stamp(dest))
            if int(d["lo"]) <= lo <= hi <= int(d["hi"]):
                print(r, "cached", flush=True)
                continue
        if provider is None:
            provider = OpenOrbit(a.openorbit)
        refresh(root, r, provider)


if __name__ == "__main__":
    main()
