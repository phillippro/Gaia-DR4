"""Check a fresh offline rerun against a release without rewriting the release.

To stage a run before changing anything, use
python3 compare_replay.py --prepare scratch/replica
and run ./run.sh from that directory. Return to this directory and compare
with python3 compare_replay.py scratch/replica.
"""
import argparse
import csv
import json
import math
import os
import re
import shutil
from pathlib import Path

from inventory import sha
from replay import STAGES, environment

ROOT = Path(__file__).resolve().parent


def prepare(dst):
    if (ROOT / "queries.jsonl").exists() and not (ROOT / "input/lcr_spectra.npz").is_file():
        raise ValueError("The full archive is required here. Use replay_indi.py for the Git data.")
    dst.mkdir(parents=True, exist_ok=False)
    for p in ROOT.iterdir():
        if p.name in ("raw", "queries", "input"):
            shutil.copytree(p, dst / p.name, ignore=shutil.ignore_patterns(".DS_Store"))
        if p.is_file() and (
            p.suffix in (".py", ".cjs", ".md", ".sh")
            or p.name
            in ("report_layout.html", "requirements.txt", "archive.csv", "environment.json")
        ):
            shutil.copy2(p, dst / p.name)
    assert not any((dst / x).exists() for x in ("scratch", "figures", "results", "REPORT.html"))
    print("Copied inputs to", dst, "without previous outputs or caches.")


def tables(path, q, strict):
    """Retain exact IDs, header, row order, counts and labels on every platform."""
    if path.suffix != ".csv" or strict:
        raise ValueError("File differs: " + str(path))
    n = 0
    with path.open(newline="") as x, q.open(newline="") as y:
        a, b = csv.reader(x), csv.reader(y)
        keys = next(a)
        if next(b) != keys:
            raise ValueError("Column names differ: " + str(path))
        from itertools import zip_longest

        for row, (l, r) in enumerate(zip_longest(a, b), start=2):
            if not l or not r or len(l) != len(r) or len(l) != len(keys):
                raise ValueError("Row mismatch: " + str(path))
            for k, u, v in zip(keys, l, r):
                if u == v:
                    continue
                if re.search("(^|_)(id|source|transit|ref|key|name)($|_)", k.lower()) or (
                    u.lstrip("-").isdigit() and v.lstrip("-").isdigit()
                ):
                    raise ValueError((path.name, k, row, u, v))
                try:
                    close = math.isclose(float(u), float(v), rel_tol=1.0e-9, abs_tol=1.0e-9)
                except ValueError:
                    close = False
                if not close:
                    raise ValueError((path.name, k, row, u, v))
                n += 1
    return n


def inspect(other, strict=False):
    if other.resolve() == ROOT:
        raise ValueError("Separate work directories are required")
    info = dict(
        environment=environment(),
        scope="Fresh result tables and figure/report rendering from frozen inputs",
    )
    for folder in ("raw", "queries", "input", "results", "figures"):
        base = Path(folder)
        ref = other / folder
        names = lambda d: {p.name for p in d.iterdir() if p.is_file() and p.name != ".DS_Store"}
        if names(base) != names(ref):
            raise ValueError((folder, sorted(names(base) ^ names(ref))))
        same, changes = 0, {}
        for name in sorted(names(base)):
            p, q = base / name, ref / name
            if os.path.samefile(p, q):
                raise ValueError("The two files are identical paths: " + str(p))
            if sha(p) == sha(q):
                same += 1
            elif folder == "figures" and not strict:
                changes[name] = "Rendering differs"
            else:
                changes[name] = tables(p, q, strict or folder in ("raw", "queries", "input"))
        info[folder] = dict(count=len(names(base)), identical=same, differences=changes)
        print(folder, same, "byte-identical files,", len(changes), "nonidentical")
    info["html_identical"] = sha("REPORT.html") == sha(other / "REPORT.html")
    if strict and not info["html_identical"]:
        raise ValueError("HTML rendering differs")
    consumed = {}
    for log in sorted((other / "scratch").glob("replay*/run.json")):
        steps = json.loads(log.read_text())["steps"]
        for item in steps:
            if item["status"] == 0:
                consumed[item["script"]] = item
    missing = [s for a in STAGES.values() for s in a if s not in consumed]
    if missing:
        raise ValueError(("Some stages have no successful command log", missing))
    info["steps"] = [consumed[s] for a in STAGES.values() for s in a]
    info["seconds"] = round(sum(x["seconds"] for x in info["steps"]), 2)
    info["identical_code"] = [
        p.name
        for p in sorted(Path().glob("*.py"))
        if (other / p).is_file() and sha(p) == sha(other / p)
    ]
    info["other_code"] = [
        p.name for p in sorted(Path().glob("*.py")) if p.name not in info["identical_code"]
    ]
    if strict and info["other_code"]:
        raise ValueError(("Scripts differ", info["other_code"]))
    print(len(info["steps"]), "completed steps. HTML byte-identical:", info["html_identical"])
    return info


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    p.add_argument(
        "--prepare", action="store_true", help="Stage a fresh copy without results and stop"
    )
    p.add_argument(
        "--strict", action="store_true", help="Require every output to match byte-for-byte"
    )
    p.add_argument("--out", type=Path, help="Write a new JSON report")
    args = p.parse_args()
    dst = args.path.resolve()
    os.chdir(ROOT)
    if args.prepare:
        prepare(dst)
        return
    result = inspect(dst, args.strict)
    if args.out:
        with args.out.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")


if __name__ == "__main__":
    main()
