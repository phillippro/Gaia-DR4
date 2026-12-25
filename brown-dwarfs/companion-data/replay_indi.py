"""Rebuild ε Indi astrometry in a separate directory from the small Git inputs.

Run python3 replay_indi.py scratch/indi. No downloads or earlier fitted
time series are required. The full spectroscopy study is a separate replay.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

from compare_replay import tables
from inventory import sha
from replay import STAGES

ROOT = Path(__file__).resolve().parent
GROUPS = {
    "astrometry": ["measure", "indi", "indi_power", "indi_primary"],
    **{s: STAGES[s] for s in ("timing", "naco", "fors")},
    "colour": ["indi_audit"],
    **{s: STAGES[s] for s in ("separate", "sensitivity")},
}


def prepare(dst):
    if dst.exists():
        raise FileExistsError(f"{dst} already exists. Use a new folder or --compare.")
    include = [
        "archive.csv", "environment.json", "requirements.txt",
        "raw/es_009_science.csv", "raw/fors_king.tsv",
        "raw/fors_field3.csv", "raw/fors_field4.csv",
    ]
    files = list(ROOT.glob("*.py")) + [ROOT / name for name in include]
    for folder, match in [
        ("input", ["image_blocks.*", "binary_fits.json", "indi_*", "fors_*"]),
        ("raw", ["ibcal_*", "indi*", "transits_*.csv"]),
    ]:
        for pattern in match:
            files.extend((ROOT / folder).glob(pattern))
    sources = sorted(set(files))
    for p in sources:
        if p.is_symlink() or not p.is_file():
            raise ValueError(p)
    dst.mkdir(parents=True)
    for p in sources:
        out = dst / p.relative_to(ROOT)
        out.parent.mkdir(exist_ok=True)
        shutil.copy2(p, out)
    assert not (dst / "results").exists()


def compare(dst, strict):
    if dst.resolve() == ROOT:
        raise ValueError("Use a separate run directory")
    expected = {
        p.name for p in (ROOT / "results").glob("*")
        if p.name.startswith(("indi_", "india_", "fors_")) or p.name == "image_measures.csv"
    }
    # These two tables belong to the independent CRIRES analysis.
    expected -= {"indi_old_calibration.csv", "indi_jband.csv"}
    actual = {p.name for p in (dst / "results").iterdir() if p.is_file() and not p.name.startswith(".")}
    if not expected or expected != actual:
        raise ValueError(("Unexpected result set", sorted(expected ^ actual)))
    changed = {}
    for name in sorted(expected):
        a, b = ROOT / "results" / name, dst / "results" / name
        if os.path.samefile(a, b):
            raise ValueError(f"Result points to original file: {name}")
        if sha(a) != sha(b):
            changed[name] = tables(a, b, strict)
    print(len(expected), "tables checked,", len(expected)-len(changed), "byte-identical.")
    if changed:
        print("Differences within 1e-9 absolute or relative tolerance", changed)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("destination", type=Path, help="New working directory for a fit")
    p.add_argument("--compare", action="store_true", help="Only validate a completed fit")
    p.add_argument("--strict", action="store_true", help="Require identical result files")
    opt = p.parse_args()
    dst = opt.destination.resolve()
    if not opt.compare:
        prepare(dst)
        print("Fresh inputs in", dst, flush=True)
        subprocess.run([sys.executable, "-c",
                        "from replay_indi import GROUPS; from replay import run; run(GROUPS)"],
                       cwd=dst, check=True)
    compare(dst, opt.strict)


if __name__ == "__main__":
    main()
