"""Recompute all 26 tables, without modifying the checked-in examples."""
import argparse
import csv
import math
import os
from pathlib import Path
import runpy
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
for key in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"


def compare(directory):
    """Protect identifiers and counts from float coercion. Allow numerical round-off only."""
    expected = ROOT / "results"
    files = sorted(p.name for p in expected.glob("*.csv"))
    if len(files) != 26 or files != sorted(p.name for p in directory.glob("*.csv")):
        raise ValueError("Unexpected set of review tables")
    for name in files:
        def rows(folder):
            with (folder / name).open(encoding="utf-8",newline="") as stream:
                return list(csv.reader(stream))
        ref, actual = rows(expected), rows(directory)
        if len(ref)!=len(actual) or ref[0]!=actual[0]:
            raise ValueError(f"{name}: schema or row count changed")
        for i,(left,right) in enumerate(zip(ref[1:],actual[1:]),2):
            if len(left)!=len(ref[0]) or len(left)!=len(right):
                raise ValueError(f"{name}:{i}: column count changed")
            for key, a, b in zip(ref[0],left,right):
                if a==b:
                    continue
                if "id" not in key.lower().split("_") and not (a.isdigit() and b.isdigit()):
                    try:
                        if math.isclose(float(a),float(b),abs_tol=2e-7,rel_tol=2e-7):
                            continue
                    except ValueError:
                        pass
                raise ValueError(f"{name}:{i} {key}: expected {a!r}, found {b!r}")
    print("All 26 numerical tables match the reference release.")


def calculate(folder):
    sys.path.insert(0, str(ROOT/"code"))
    os.environ["SNOWLINE_OUT"] = str(folder)
    for name in ("audit", "design", "influence", "verify"):
        print("Running",name,flush=True)
        runpy.run_path(str(ROOT / "code" / (name + ".py")),run_name="__main__")
    compare(folder)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable scientific checks.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Keep the regenerated CSV tables in a new directory")
    args=parser.parse_args()
    if args.out is None:
        with tempfile.TemporaryDirectory(prefix="snowline-") as work:
            calculate(Path(work))
    else:
        args.out.mkdir(parents=True,exist_ok=False)
        calculate(args.out.resolve())
