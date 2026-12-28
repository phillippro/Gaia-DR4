"""Check the historical DR4 DataLink snapshots. Only --get makes network calls."""
import argparse
import gzip
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import parse_qs, urlsplit
from queries import epochs

ROOT = Path(__file__).resolve().parent
GROUPS = ("bright", "faint", "orbit", "focus", "check")


def ledger():
    order = {}
    with gzip.open(ROOT / "inputs/transit_order.csv.gz", "rb") as source:
        if next(source).strip() != b"source_id,transit_id":
            raise ValueError("Invalid transit index")
        for i, line in enumerate(source):
            key = line.strip()
            if key in order:
                raise ValueError("Duplicate transit")
            order[key] = i
    records = {}
    sources = set()
    for group in GROUPS:
        batch = json.loads((ROOT / f"results/{group}_packets.json").read_text())
        jobs = json.loads((ROOT / f"inputs/{group}.json").read_text())
        if {k: r["url"] for k, r in batch.items()} != jobs:
            raise ValueError(f"Inconsistent requests for {group}")
        for i in range(len(batch)):
            name = f"{group}_{i:03d}.csv"
            row = batch[name]
            ids = parse_qs(urlsplit(row["url"]).query)["ID"][0].split(",")
            if (row["url"] != epochs(ids) or not all(x.isdigit() for x in ids)
                    or len(ids) != len(set(ids)) or len(ids) != row["sources"]
                    or sources.intersection(ids)):
                raise ValueError(f"Unexpected source list for {name}")
            sources.update(ids)
            records[name] = row
    if (len(records), len(sources), len(order)) != (136, 1632, 153961):
        raise ValueError("Incomplete packet index")
    return records, order


def check(data, record, order):
    """Permit changed row order and line endings only. Verify all bytes afterward."""
    def matches(payload):
        return (len(payload) == record["bytes"]
                and hashlib.sha256(payload).hexdigest() == record["sha256"])
    if matches(data):
        return data
    header, *rows = data.splitlines()
    if len(rows) != record["transits"]:
        raise ValueError("Transit count differs from the frozen response")

    def index(line):
        _, sid, transit, _ = line.split(b",", 3)
        return order[sid + b"," + transit]

    rows.sort(key=index)
    restored = b"\n".join([header, *rows, b""])
    if not matches(restored):
        raise ValueError("The ESA reply differs from the historical data")
    return restored


def retrieve(destination, record, order):
    destination.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as d:
        path = Path(d) / "reply"
        subprocess.run([
            "curl", "-fsSL", "--proto", "=https", "--proto-redir", "=https",
            "--compressed", "--retry", "2", "--retry-delay", "15",
            "--connect-timeout", "30", "--max-time", "1200",
            "--output", str(path), record["url"],
        ], check=True)
        data = check(path.read_bytes(), record, order)
        packed = Path(d) / "verified.gz"
        packed.write_bytes(gzip.compress(data, compresslevel=3, mtime=0))
        os.link(packed, destination)  # Never replace an existing file.


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--get", action="store_true", help="Request missing packets from ESA")
    parser.add_argument("--directory", type=Path, default=ROOT / "raw",
                        help="Existing or target directory, defaults to raw/")
    args = parser.parse_args()
    records, order = ledger()
    missing = []
    for name, record in records.items():
        path = args.directory / name
        packed = path.with_suffix(".csv.gz")
        if args.get and not (path.exists() or packed.exists()):
            print("Retrieving", name, flush=True)
            retrieve(packed, record, order)
        if path.is_file():
            data = path.read_bytes()
        elif packed.is_file():
            data = gzip.decompress(packed.read_bytes())
        else:
            missing.append(name)
            continue
        if hashlib.sha256(data).hexdigest() != record["sha256"] or len(data) != record["bytes"]:
            raise SystemExit(f"Cached file differs from ledger for {name}. Keep it separate and retry.")
    print(f"Verified {len(records)-len(missing)}/{len(records)} ESA epoch packets.")
    if missing:
        raise SystemExit("For CCD replay use python3 fetch_epochs.py --get. "
                         "For offline results use python3 replay.py --tables --no-tex.")


if __name__ == "__main__":
    main()
