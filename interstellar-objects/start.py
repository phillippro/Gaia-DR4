"""Check the archived snapshot and derive working lists using only the standard library."""

import argparse
import csv
import hashlib
import io
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "baseline"
INPUT = ROOT / "phase2" / "inputs"


PARTS = {
    "data/af_windows.parquet": 12,
    "cache/de440s.bsp": 6,
}


def restore_snapshot(name, digest):
    """Restore an absent split file after checking the original byte digest."""
    target = BASE / name
    if name not in PARTS or target.exists():
        return
    target.parent.mkdir(exist_ok=True, parents=True)
    parts = ROOT / "snapshot-parts"
    total = hashlib.sha256()
    # Keep the temporary file on the same filesystem as the destination.
    with tempfile.TemporaryDirectory(dir=target.parent) as directory:
        temp = Path(directory) / target.name
        with temp.open("wb") as out:
            for i in range(PARTS[name]):
                part = parts / f"{target.name}.{i:03d}"
                if not part.is_file():
                    raise SystemExit(
                        f"Missing {part.name}. Check out the complete snapshot-parts directory."
                    )
                with part.open("rb") as source:
                    for chunk in iter(lambda: source.read(1 << 20), b""):
                        total.update(chunk)
                        out.write(chunk)
        if total.hexdigest() != digest:
            raise SystemExit(
                f"Checksum mismatch in parts for {name}. The file was not installed."
            )
        if not target.exists():
            temp.replace(target)
            print(f"Restored {name}.", flush=True)


def verify_baseline():
    lines = (BASE / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest, name = line.split(maxsplit=1)
        restore_snapshot(name, digest)
        h = hashlib.sha256()
        with (BASE / name).open("rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != digest:
            raise SystemExit(
                f"Different bytes in baseline/{name}. Use a fresh extraction to compare."
            )
    print(f"Verified {len(lines)} baseline files.", flush=True)


def read_csv(name):
    with (BASE / "results" / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def as_csv(rows):
    stream = io.StringIO(newline="")
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue().encode("utf-8")


def build():
    screen = read_csv("screening.csv")
    counts = Counter(s["flag"] for s in screen)
    if len(set(s["source_id"] for s in screen)) != 1957 or len(screen) != 1957:
        raise SystemExit("Unexpected source list.")
    good = defaultdict(list)
    for t in read_csv("motion.csv"):
        if (
            int(t["nCCD"]) >= 3
            and float(t["span_s"]) >= 9
            and int(t["transit_flag"]) == 1
        ):
            good[t["source_id"]].append(t)
    work = []
    for s in screen:
        if s["flag"] not in {"POOR_FIT", "UNDERCONSTRAINED"}:
            continue
        rows = good[s["source_id"]]
        best = max((abs(float(t["z_static"])) for t in rows), default=None)
        if rows and not math.isclose(best, float(s["max_abs_static"]), abs_tol=1e-8):
            raise SystemExit(f"Motion inconsistency for {s['source_id']}")
        if len(rows) != int(float(s["n_slope"] or 0)):
            raise SystemExit(f"Number of slopes changed for {s['source_id']}")
        band = ("A" if best > 5 else "B" if best > 3 else "C") if rows else "D"
        work.append(
            dict(
                band=band,
                **{
                    k: s[k]
                    for k in [
                        "source_id",
                        "flag",
                        "n_sm",
                        "n_af",
                        "arc_h",
                        "n_slope",
                        "max_abs_static",
                        "max_abs_chain",
                        "approx_G",
                        "check",
                    ]
                },
            )
        )
    work.sort(
        key=lambda row: (
            row["band"],
            -float(row["max_abs_static"] or "0"),
            int(row["source_id"]),
        )
    )
    batches = Counter(s["band"] for s in work)
    if (
        batches != {"A": 8, "B": 15, "C": 819, "D": 566}
        or counts["POOR_FIT"] != 1043
        or counts["UNDERCONSTRAINED"] != 365
    ):
        raise SystemExit(f"Unexpected screening counts {batches}")
    primary = [r for r in work if r["band"] == "A"]
    transits = [
        t
        for row in primary
        for t in sorted(good[row["source_id"]], key=lambda t: int(t["transit_id"]))
    ]
    print(
        f"Unresolved {len(work)}. A {batches['A']}, B {batches['B']}, C {batches['C']}, D {batches['D']}."
    )
    print(
        f"First review covers {len(primary)} sources and {len(transits)} usable slope measurements."
    )
    return {
        "unresolved.csv": work,
        "priority.csv": primary,
        "priority_transits.csv": transits,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--rebuild-inputs",
        action="store_true",
        help="Regenerate only the three derived CSVs under phase2/inputs.",
    )
    parser.add_argument(
        "--fit",
        action="store_true",
        help="Also run the archived Python tests and four C++ fits in a temporary working directory.",
    )
    args = parser.parse_args()
    verify_baseline()
    for name, rows in build().items():
        path = INPUT / name
        expected = as_csv(rows)
        if args.rebuild_inputs:
            INPUT.mkdir(parents=True, exist_ok=True)
            path.write_bytes(expected)
        if not path.exists() or path.read_bytes() != expected:
            raise SystemExit(
                f"Derived input differs: {name}. Inspect edits before using --rebuild-inputs."
            )
    print("Review lists match the saved per-transit measurements.", flush=True)
    if args.fit:
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            PYTHONDONTWRITEBYTECODE="1",
            PYTHONOPTIMIZE="0",
        )
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(
                [sys.executable, "-B", str(BASE / "tests" / "check.py"), "--fit"],
                cwd=tmp,
                env=env,
                check=True,
            )


if __name__ == "__main__":
    main()
