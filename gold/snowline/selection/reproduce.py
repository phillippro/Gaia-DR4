"""Recalculate every summary from the saved native fits in a separate directory.

With no arguments this runs every stage, including all Monte Carlo calibration,
and compares the resulting columns with the frozen reference tables. Use
--quick for a deterministic subset plus a sampling and input audit.
"""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

for key in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
):
    os.environ[key] = "1"

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
REF = HERE / "results"
QUICK = (
    "audit",
    "external",
    "fields",
    "pipelines",
    "overlap",
    "cadence_check",
    "diagnose",
    "stages",
    "transfer_check",
    "volume",
    "epoch_retention",
)
MORE = (
    "scaling",
    "mass_checks",
    "balance",
    "peaks",
    "drift",
    "power",
    "guard",
    "rotation",
    "conditional",
    "compatibility",
    "joint",
    "boundary",
    "star_checks",
    "orbit_uncertainty",
    "entrants",
    "volume_catalogue",
    "volume_power",
    "volume_rates",
    "volume_nss",
    "volume_stellar",
    "volume_hrd",
    "volume_conditional",
    "volume_joint",
    "volume_orbits",
    "heavy",
    "physical",
    "intact",
    "precision",
    "local_bands",
    "wide_orbits",
    "cui",
    "legacy",
    "baseline",
    "motion",
    "velocity",
    "gilbert",
    "gilbert_response",
    "time_window",
    "score_parts",
    "peak_stress",
)


def hash_check(folder):
    manifest = folder / "SHA256SUMS"
    expected = {
        p.relative_to(folder).as_posix()
        for p in folder.rglob("*")
        if p.is_file() and p != manifest and not p.name.startswith(".")
    }
    listed = set()
    for line in manifest.read_text().splitlines():
        h, name = line.split("  ", 1)
        if name not in expected or name in listed:
            raise ValueError(f"Unexpected or duplicate file {name}")
        if sha256((folder / name).read_bytes()).hexdigest() != h:
            raise ValueError(f"Changed input {name}")
        listed.add(name)
    if listed != expected:
        raise ValueError(f"Unlisted inputs {expected-listed}")
    print(f"Verified {len(listed)} file hashes in {folder.name}", flush=True)


def compare(path):
    reference = REF / path.name
    if not reference.is_file():
        raise FileNotFoundError(reference)
    if reference.read_bytes() == path.read_bytes():
        return True
    # Never cast large integer identifiers or count columns to floating point.
    a, b = [pd.read_csv(q, sep="\t", low_memory=False) for q in (path, reference)]
    if a.shape != b.shape or a.columns.tolist() != b.columns.tolist():
        raise ValueError("Changed dimensions or columns for " + str(path))
    for k in a.columns:
        x, y = a[k], b[k]
        tag = path.name + " / " + k
        if k in ("source_id", "donor_id", "region") or not (
            x.dtype.kind == "f" or y.dtype.kind == "f"
        ):
            pd.testing.assert_series_equal(x, y, check_exact=True, obj=tag)
        else:
            np.testing.assert_allclose(x, y, rtol=2e-7, atol=2e-8, equal_nan=True, err_msg=tag)
    return False


def check_all(out, full):
    outputs = sorted(out.glob("*.tsv"))
    if not outputs:
        raise RuntimeError("No regenerated tables")
    if full and {f.name for f in outputs} != {f.name for f in REF.glob("*.tsv")}:
        raise ValueError("Output manifest differs from the release")
    n = sum(compare(f) for f in outputs)
    print(f"{len(outputs)} tables verified. {n} are byte-identical.", flush=True)


def compiler(temp, lib):
    if lib is not None:
        if not lib.is_file():
            raise FileNotFoundError(lib)
        return lib.resolve()
    cc = shutil.which("cc")
    if sys.platform not in ("darwin", "linux") or cc is None:
        print("Using the slower NumPy-only margin calculation", flush=True)
        return None
    dest = temp / "margin.so"
    shared = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    try:
        subprocess.run(
            [cc, "-O3", "-fPIC", "-std=c99", shared, str(HERE / "margin.c"), "-o", str(dest)],
            check=True,
        )
    except (OSError, subprocess.CalledProcessError):
        print("No C helper available. Using NumPy for the margin calculation.", flush=True)
        return None
    return dest


def run(script, *args):
    line = [sys.executable, "-B", "-u", str(HERE / (script + ".py")), *map(str, args)]
    print("Running", script, flush=True)
    start = time.monotonic()
    subprocess.run(line, check=True, cwd=HERE)
    print(script, "complete in", round(time.monotonic() - start, 1), "seconds", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="Fresh output directory. Default is temporary.")
    p.add_argument(
        "--quick",
        action="store_true",
        help="Skip the larger simulation searches and bootstrap suites.",
    )
    p.add_argument("--lib", type=Path, help="Use an existing shared library compiled from margin.c")
    p.add_argument("--numpy", action="store_true", help="Skip the C accelerator")
    p.add_argument(
        "--no-compare",
        action="store_true",
        help="Write tables for inspection without comparing references",
    )
    args = p.parse_args()
    if args.no_compare and not args.out:
        p.error("Specify --out when omitting the reference comparison.")
    if args.out and args.out.exists():
        p.error("Please use a new directory.")
    hash_check(INPUTS)
    if not args.no_compare:
        hash_check(REF)
    with tempfile.TemporaryDirectory(prefix="dr4-selection-") as temp:
        tmp = Path(temp)
        out = args.out.resolve() if args.out else tmp / "new"
        out.mkdir(parents=True)
        lib = None if args.numpy else compiler(tmp, args.lib)
        env = os.environ.copy()
        if lib is not None:
            env["MARGIN_LIB"] = str(lib)
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-m",
                "unittest",
                "-v",
                "test_selection",
                "test_physical",
                "test_results",
                "test_survey",
            ],
            cwd=HERE,
            env=env,
            check=True,
        )
        for script in QUICK + (() if args.quick else MORE):
            extra = (
                ["--lib", lib]
                if lib
                and script in ("conditional", "compatibility", "volume_conditional", "peak_stress")
                else []
            )
            run(script, "--out", out, *extra)
        if not args.no_compare:
            check_all(out, not args.quick)
    if args.out:
        print("Tables written to", args.out.resolve())


if __name__ == "__main__":
    main()
