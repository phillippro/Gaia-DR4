"""Recover the frozen two-field DR4 sample from public ESA Golden Sample files.

Example: python fetch.py input
Cache files are checked against the published manifests on every run. Reuse a
separate existing directory of verified downloads with --cache /path/to/cache.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
from urllib.parse import urlsplit

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests

HERE = Path(__file__).resolve().parent
EXPECTED = {
    ("LMC", "epoch"): 89828,
    ("SMC", "epoch"): 102089,
    ("LMC", "ccd"): 83771,
    ("SMC", "ccd"): 94536,
}


def rows(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def validate(path, entry):
    if path.stat().st_size != int(entry["size_bytes"]):
        raise ValueError(f"Unexpected file size for {path}")
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    if digest.hexdigest() != entry["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {path}")


def download(entry, cache):
    url = entry["url"]
    parts = urlsplit(url)
    if parts.scheme != "https" or parts.hostname != "cdn.gea.esac.esa.int":
        raise ValueError(f"Expected a public ESA CDN URL, got {url}")
    path = cache / Path(parts.path).name
    if path.exists():
        validate(path, entry)
        return path
    for attempt in range(3):
        with NamedTemporaryFile(prefix=path.name + ".", dir=cache, delete=False) as tmp:
            staging = Path(tmp.name)
        try:
            with requests.get(url, stream=True, timeout=(30, 180)) as r:
                r.raise_for_status()
                with staging.open("wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            validate(staging, entry)
            os.replace(staging, path)
            print("Verified", path.name, flush=True)
            return path
        except (requests.RequestException, ValueError):
            if attempt == 2:
                raise
            time.sleep(2 ** (attempt + 1))
        finally:
            staging.unlink(missing_ok=True)


def subset(files, ids, field, product, out):
    # Do not round 64-bit identifiers through floating point. Preserve ESA's
    # within-file row order, including any failed or partially flagged visits.
    keys = pa.array(sorted(ids), type=pa.int64())
    batches = []
    seen = set()
    for path in files:
        for batch in pq.ParquetFile(path).iter_batches(
            batch_size=16384, use_threads=False
        ):
            selected = batch.filter(pc.is_in(batch.column("source_id"), value_set=keys))
            if not len(selected):
                continue
            for key in zip(
                selected.column("source_id").to_pylist(),
                selected.column("transit_id").to_pylist(),
            ):
                if key in seen:
                    raise ValueError(f"Duplicate (source_id, transit_id) {key}")
                seen.add(key)
            batches.append(selected)
    if len(seen) != EXPECTED[field, product] or {s for s, _ in seen} != ids:
        raise ValueError(f"Incomplete {field} {product}: {len(seen)} transits")
    table = pa.Table.from_batches(batches)
    dest = out / f"{field}_{product}.parquet"
    with NamedTemporaryFile(dir=out, delete=False) as tmp:
        staging = Path(tmp.name)
    try:
        pq.write_table(table, staging, compression="zstd")
        os.replace(staging, dest)
    finally:
        staging.unlink(missing_ok=True)
    print(f"{dest}: {len(ids):,} sources, {len(table):,} transits", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", nargs="?", default=Path("input"), type=Path)
    parser.add_argument("--cache", type=Path, help="Shard directory (default OUT/raw)")
    parser.add_argument("--workers", type=int, choices=[1, 2, 3], default=3)
    args = parser.parse_args()
    cache = args.cache or args.out / "raw"
    args.out.mkdir(parents=True, exist_ok=True)
    cache.mkdir(parents=True, exist_ok=True)
    sources = rows("stars.csv")
    if len(sources) != 2240 or len({int(r["source_id"]) for r in sources}) != 2240:
        raise ValueError("Expected 2,240 distinct targets in stars.csv")
    for product, manifest in [
        ("epoch", "astrometry_sources.csv"),
        ("ccd", "photometry_sources.csv"),
    ]:
        entries = rows(manifest)
        with ThreadPoolExecutor(args.workers) as pool:
            paths = list(pool.map(lambda row: download(row, cache), entries))
        for field in ("LMC", "SMC"):
            ids = {int(r["source_id"]) for r in sources if r["field"] == field}
            shards = [p for p, r in zip(paths, entries) if r["field"] == field]
            subset(shards, ids, field, product, args.out)


if __name__ == "__main__":
    main()
