"""Optional check of visit reduction from the public Gaia data products.

Without --download this is fully offline. Use --parent to read the archived
epoch files with their original names and check their recorded hashes.
Otherwise read or retrieve fresh packets in an independent cache, using the
same source order as coverage.tsv. No path here overwrites the reduced data.
"""
import argparse
from collections import Counter, deque
from itertools import groupby
import gzip
import io
import json
import math
from pathlib import Path
from urllib.request import Request, urlopen
import zipfile
from tempfile import NamedTemporaryFile

from select_stars import DATA, OUT, digest, index, read
from counts import check_counts
from queries import epoch
from reduce import one, decode


def request_text(ids):
    return epoch(ids) + "&USE_ZIP_ALWAYS=true"


def extract(payload):
    """Handle a CSV, gzip CSV or a ZIP containing one or more CSV members."""
    stream = io.BytesIO(payload)
    if zipfile.is_zipfile(stream):
        out = io.BytesIO()
        header = None
        with zipfile.ZipFile(stream) as z:
            for item in z.namelist():
                if not item.lower().endswith(".csv"):
                    continue
                name, body = z.read(item).split(b"\n", 1)
                if header is None:
                    header = name
                    out.write(header + b"\n")
                if name != header or not body.endswith(b"\n"):
                    raise ValueError("Inconsistent Gaia product or incomplete member")
                out.write(body)
        payload = out.getvalue()
    elif payload[:2] == b"\x1f\x8b":
        payload = gzip.decompress(payload)
    if not payload.startswith(b"solution_id,source_id,transit_id,") or not payload.endswith(b"\n"):
        raise ValueError("Expected a Gaia epoch astrometry CSV response")
    return payload


def fetch(path, ids):
    """Issue one public request. Verify IDs and CSV format before promoting."""
    if path.exists():
        raise FileExistsError(str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    req = Request(request_text(ids), headers={"User-Agent": "Gaia-annual-orbit-replay/2.0"})
    with urlopen(req, timeout=600) as response:
        raw = extract(response.read())
    with NamedTemporaryFile(dir=path.parent, suffix=".gz", delete=False) as tmp:
        stage = Path(tmp.name)
    try:
        stage.write_bytes(gzip.compress(raw, compresslevel=3, mtime=0))
        rows = decode(stage, ids)
        for sid, group in rows.items():
            assert len(group) == len({r["transit_id"] for r in group}), sid
        stage.rename(path)
    finally:
        stage.unlink(missing_ok=True)


def plan(coverage, cache, parent):
    if parent:
        for job, group in groupby(coverage, key=lambda r: r["packet"]):
            path = cache / Path(job).name if job.startswith("new/") else parent / job
            yield job, path, [r for r in group]
    else:
        for start in range(0, len(coverage), 18):
            file = f"batch_{start//18:03d}.csv.gz"
            yield file, cache / file, coverage[start : start + 18]


def compare(x, y):
    # A new archive response may have a different ordering of the transits.
    for k, want in y.items():
        val = x.get(k, "")
        if k == "packet" or str(val) == want:
            continue
        if k in ("source_id", "transit_id", "run", "band", "interval", "status", "gate_weights"):
            raise ValueError((k, val, want))
        a, b = float(val), float(want)
        assert (math.isnan(a) and math.isnan(b)) or math.isclose(
            a, b, abs_tol=2.0e-5, rel_tol=1.0e-9
        ), (k, val, want)


def replay(cache, parent=None, download=False, manifest=None):
    cov = list(read(OUT / "coverage.tsv"))
    assert len(cov) == 4820
    jobs = list(plan(cov, cache, parent))
    if manifest is not None:
        with manifest.open("x", encoding="utf8") as h:
            h.write("file\tsources\turl\n")
            for key, path, group in jobs:
                ids = [v["source_id"] for v in group]
                h.write(f"{key}\t{len(ids)}\t{request_text(ids)}\n")
        print("Wrote", len(jobs), "requests to", manifest)
        return
    roster = index(OUT / "roster.tsv")
    total = check_counts()
    hashes = json.loads((DATA / "raw_sha256.json").read_text())
    if parent:
        assert {j for j, p, d in jobs} == set(hashes)
    stream = iter(groupby(read(DATA / "visits.tsv.gz"), key=lambda r: r["source_id"]))
    seen = set()
    count = Counter()
    for n, (key, path, group) in enumerate(jobs, 1):
        ids = [z["source_id"] for z in group]
        if not path.is_file() and path.with_name(path.name + ".gz").is_file():
            path = path.with_name(path.name + ".gz")
        if not path.is_file():
            if not download:
                raise FileNotFoundError(str(path))
            fetch(path, ids)
        if parent:
            assert digest(path) == hashes[key], f"Unexpected raw packet hash for {key}"
        data = decode(path, ids)
        for row, sid in zip(group, ids):
            assert sid not in seen
            seen.add(sid)
            item = dict(roster[sid], agis_count=total[sid]["astrometric_n_good_obs_al"])
            record, visits = one(item, data[sid], key)
            compare(record, row)
            count["sources"] += 1
            count["accepted_CCDs"] += record["accepted"]
            if row["status"] != "ok":
                assert not visits
                continue
            source, items = next(stream)
            assert source == sid
            expected = {r["transit_id"]: r for r in items}
            assert set(expected) == {v["transit_id"] for v in visits}
            for v in visits:
                compare(v, expected[v["transit_id"]])
            count["visits"] += len(visits)
            count["retained"] += 1
        if n % 40 == 0:
            print("Verified packets", n, "of", len(jobs), "sources", len(seen))
    assert next(stream, None) is None and seen == set(roster)
    print("Source and visit replay passed", dict(count))
    return dict(count)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument(
        "--parent",
        type=Path,
        help="Unmodified apjl_followup tree for previously archived products.",
    )
    arg.add_argument(
        "--cache",
        type=Path,
        required=True,
        help="Epoch cache or a new directory for fresh packets.",
    )
    arg.add_argument(
        "--manifest", type=Path, help="Only write a fresh list of download URLs and exit."
    )
    arg.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing batches from ESA one request at a time.",
    )
    args = arg.parse_args()
    if args.parent and (args.download or args.manifest):
        arg.error(
            "Use the unmodified original packets with --parent. For an independent request plan omit --parent."
        )
    replay(**vars(args))
