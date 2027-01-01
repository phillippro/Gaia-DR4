"""Compare full replay outputs with the archived fits, using only Python."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path

from compare import ROOT, read, rows

KEYS = {
    "results": ("case", "model"),
    "intervals": ("case", "model", "trend", "metric"),
    "deletions": ("case", "model", "host"),
    "integration": ("case", "model", "trend"),
    "curves": ("case", "model", "trend", "predictor"),
}
EXACT = {"case", "model", "trend", "n", "samples", "scrambles", "host", "metric",
         "win_hosts", "omit_min", "omit_max"}


def indexed(name, data):
    result = {}
    for r in data:
        # CSV libraries can serialize the same knot with different last digits.
        key = tuple(round(float(r[k]), 12) if k == "predictor" else r[k] for k in KEYS[name])
        if key in result:
            raise ValueError(f"Duplicate row in {name} for {key}")
        result[key] = r
    return result


def compare_table(name, target, actual, atol=1e-8, rtol=1e-7):
    left, right = indexed(name, target), indexed(name, actual)
    if left.keys() != right.keys():
        raise ValueError(f"Different row labels in {name}, first mismatch {next(iter(left.keys() ^ right.keys()))}")
    differences = 0
    largest = 0.
    first = None
    for key, r in left.items():
        s = right[key]
        if r.keys() != s.keys():
            raise ValueError(f"Different column labels in {name}")
        for field, v in r.items():
            if field in EXACT:
                same = v == s[field]
            else:
                a, b = float(v), float(s[field])
                if not (isfinite(a) and isfinite(b)):
                    raise ValueError(f"Nonfinite {field} in {name} at {key}")
                largest = max(largest, abs(a-b))
                same = isclose(a, b, abs_tol=atol, rel_tol=rtol)
            if not same:
                differences += 1
                if first is None:
                    first = f"{key} {field}, stored {v}, observed {s[field]}"
    return differences, largest, first


def check(case, folder, atol, rtol):
    total = 0
    for name in KEYS:
        target = rows(read(name), case=case)
        if not target and name == "curves":
            continue
        with (folder / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
            actual = list(csv.DictReader(stream))
        diffs, maximum, first = compare_table(name, target, actual, atol, rtol)
        print(f"{name}  {len(target)} rows  maximum absolute numeric difference {maximum:.4g}"
              f"  {diffs} mismatches")
        if first:
            print("  First mismatch", first)
        total += diffs
    return total


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=[r["case"] for r in read("cases")])
    parser.add_argument("--atol", type=float, default=1.e-8)
    parser.add_argument("--rtol", type=float, default=1.e-7)
    args = parser.parse_args()
    if not all(isfinite(x) and x >= 0 for x in (args.atol, args.rtol)):
        parser.error("Expected finite, nonnegative tolerances")
    directory = ROOT / "tmp/replay" / args.case
    if not (directory / "results.csv").is_file():
        parser.error(f"Run python3 code/inference.py {args.case} first")
    if check(args.case, directory, args.atol, args.rtol):
        raise SystemExit("Replay differs from the archive. Check the numerical environment and integration errors.")
