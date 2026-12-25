"""Recheck the archived fits or rebuild the numerical follow-up in a separate directory."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

for env in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[env] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
import pandas as pd

from kepler_fit import compile_library
from inventory.build import compile_system
from orbit_checks import CASES

HERE = Path(__file__).resolve().parent
FIVE = HERE / "inventory"


def verify(path):
    names = {
        f.relative_to(path).as_posix(): f
        for f in path.rglob("*")
        if f.is_file() and f.name != "SHA256SUMS" and not f.name.startswith(".")
    }
    for line in (path / "SHA256SUMS").read_text().splitlines():
        h, key = line.split("  ", 1)
        f = names.pop(key)
        if sha256(f.read_bytes()).hexdigest() != h:
            raise ValueError("Changed file " + str(f))
    if names:
        raise ValueError("Unlisted files " + str(list(names)))
    print("Verified", path, flush=True)


def run(where, script, *args):
    cmd = [sys.executable, "-B", "-u", *script.split(), *map(str, args)]
    print("Running", where.name, *cmd[3:], flush=True)
    now = time.monotonic()
    subprocess.run(cmd, cwd=where, check=True)
    print(script, "finished after", round(time.monotonic() - now, 1), "seconds", flush=True)


def test():
    for root in (HERE, FIVE):
        verify(root / "inputs")
        verify(root / "results")
    run(HERE, "-m unittest -v test_orbits test_delivery")
    run(FIVE, "-m unittest -v test_inventory test_tables test_forecasts")


def check_archive(folder, reference):
    """Check decoded or pilot arrays, independent of the container compression."""
    files = {f.name for f in reference.glob("*.npz")}
    if files != {f.name for f in folder.glob("*.npz")}:
        raise ValueError("Different fit archive contents")
    identical = 0
    for file in sorted(files):
        if (folder / file).read_bytes() == (reference / file).read_bytes():
            identical += 1
            continue
        with np.load(folder / file) as a, np.load(reference / file) as b:
            if sorted(a.files) != sorted(b.files):
                raise ValueError("Different archive keys")
            for name in a.files:
                np.testing.assert_allclose(a[name], b[name], rtol=2.0e-6, atol=5.0e-7, err_msg=file)
    print(folder.name, len(files), "archives matched", identical, "byte-identical", flush=True)


def primary(out, lib, integrate, sample):
    d = HERE / "inputs"
    pilot = d / "chains"
    folder = d / "draws"
    if sample:
        pilot = out.parent / "pilots_three"
        for template, args in [
            ("joint", "--modes joint"),
            ("early", "--modes early --reps 2"),
            ("updated", "--modes updated"),
            ("updated", "--hd 26161 --modes broad_visit broad_nightly --reps 2"),
            ("updated", "--hd 68988 --modes updated_no_activity --reps 2"),
            ("updated", "--modes updated_gaia --reps 2"),
        ]:
            run(
                HERE,
                "sample.py",
                "--lib",
                lib,
                "--starts",
                d / (template + "check.json"),
                "--out",
                pilot,
                *args.split()
            )
        check_archive(pilot, d / "chains")
    if integrate:
        folder = out.parent / "integrals_three"
        run(
            HERE,
            "importance.py",
            "--out",
            folder,
            "--folder",
            pilot,
            "--lib",
            lib,
            "--modes",
            *CASES
        )
        (folder / "importance.tsv").replace(out / "importance.tsv")
        check_archive(folder, d / "draws")
    run(HERE, "posterior.py", "--modes", *CASES, "--folder", pilot, "--out", out)
    for script in ("forecast_rv.py", "orbit_checks.py", "historical.py", "visit_design.py"):
        run(HERE, script, "--out", out, "--lib", lib, "--folder", folder)


def inventory(out, lib, integrate, sample):
    d = FIVE / "inputs"
    pilot = d / "chains"
    folder = d / "draws"
    if sample:
        pilot = out.parent / "pilots_five"
        for tag, seed in (
            ("joint", "modes5"),
            ("gaps", "modes5gaps"),
            ("no_binary", "modes5alt"),
            ("slow_binary", "modes5"),
        ):
            run(
                FIVE,
                "pilots.py",
                "--lib",
                lib,
                "--out",
                pilot,
                "--search",
                d / (seed + ".json"),
                "--modes",
                tag,
            )
        run(
            FIVE,
            "pilots.py",
            "--lib",
            lib,
            "--out",
            pilot,
            "--search",
            d / "modes_entry.json",
            "--hd",
            169830,
            183263,
            "--modes",
            "joint",
        )
        run(
            FIVE,
            "pilots.py",
            "--lib",
            lib,
            "--out",
            pilot,
            "--search",
            d / "modes_nightly.json",
            "--hd",
            142,
            62364,
            169830,
            183263,
            "--modes",
            "nightly",
        )
        check_archive(pilot, d / "chains")
    if integrate:
        folder = out.parent / "integrals_five"
        run(
            FIVE,
            "integrate.py",
            "--lib",
            lib,
            "--out",
            folder,
            "--folder",
            pilot,
            "--hd",
            142,
            62364,
            72659,
            156279,
            204313,
            169830,
            183263,
            "--modes",
            "joint",
            "gaps",
            "no_binary",
            "slow_binary",
            "nightly",
        )
        (folder / "importance.tsv").replace(out / "importance.tsv")
        direct = out.parent / "direct"
        direct.mkdir()
        for name in ("draws_joint_72659.npz", "draws_gaps_72659.npz"):
            (folder / name).replace(direct / name)
        check_archive(direct, d / "direct")
        anneal = out.parent / "annealing"
        run(FIVE, "bridge.py", "--folder", pilot, "--lib", lib, "--out", anneal)
        run(FIVE, "bridge.py", "--collect", anneal, "--out", out, "--folder", folder)
        check_archive(folder, d / "draws")
        deeper = out.parent / "deeper"
        run(
            FIVE,
            "bridge.py",
            "--folder",
            pilot,
            "--lib",
            lib,
            "--out",
            deeper,
            *"--modes gaps --first 4 --reps 4 --particles 16384 --steps 10 --cold 40".split()
        )
        check_archive(deeper, d / "deeper")
        run(FIVE, "visit_refit.py", "--lib", lib, "--pilot", pilot, "--out", out)
    else:
        deeper = d / "deeper"
    run(FIVE, "validate_tail.py", "--folder", deeper, "--main", folder, "--out", out)
    run(FIVE, "secondary.py", "--out", out)
    run(FIVE, "harps_n.py", "--folder", folder, "--out", out)
    run(FIVE, "crossings.py", "--out", out)
    run(FIVE, "assess.py", "--lib", lib, "--out", out, "--folder", folder, "--pilot", pilot)
    run(FIVE, "prospects.py", "--lib", lib, "--out", out, "--folder", folder)
    run(FIVE, "migrations.py", "--out", out, "--folder", folder)
    run(FIVE, "mass_scale.py", "--out", out, "--folder", folder)
    run(FIVE, "ranking.py", "--out", out, "--first", out.parent / "three")
    first = out.parent / "integrals_three" if integrate else HERE / "inputs/draws"
    run(FIVE, "forecast_check.py", "--out", out, "--folder", folder, "--first", first)
    run(FIVE, "visit_check.py", "--lib", lib, "--out", out, "--folder", folder)
    run(FIVE, "profiles.py", "--lib", lib, "--out", out)
    run(FIVE, "stellar_profile.py", "--lib", lib, "--out", out, "--profiles", out / "profiles.tsv")


def compare(out, ref, integrate):
    expected = {v.name for v in ref.glob("*.tsv")}
    if not integrate:
        expected.difference_update({"importance.tsv", "bridge.tsv", "visit_refit.tsv"})
    if expected != {v.name for v in out.glob("*.tsv")}:
        raise ValueError("Check product set")
    identical = 0
    for name in sorted(expected):
        if (out / name).read_bytes() == (ref / name).read_bytes():
            identical += 1
            continue

        def read(path):
            d = pd.read_table(path / name, low_memory=False)
            if name == "importance.tsv":
                d = d.sort_values(["hd", "mode", "run"]).reset_index(drop=True)
            return d

        a, b = read(out), read(ref)
        pd.testing.assert_frame_equal(a, b, rtol=2.0e-6, atol=5.0e-7)
        print("Matched numerically", name, flush=True)
    print(out.name, len(expected), "tables matched", identical, "byte-identical", flush=True)


def execute(root, args):
    integrate = args.integrate or args.sample
    for name, location, compile_fn, compute in [
        ("three", HERE, compile_library, primary),
        ("five", FIVE, compile_system, inventory),
    ]:
        out = root / name
        out.mkdir(parents=True, exist_ok=False)
        with tempfile.TemporaryDirectory() as d:
            lib = compile_fn(Path(d))
            compute(out, lib, integrate, args.sample)
        compare(out, location / "results", integrate)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--quick", action="store_true", help="Check integrity and run the tests only")
    g.add_argument(
        "--integrate", action="store_true", help="Generate new importance draws from the pilots"
    )
    g.add_argument(
        "--sample",
        action="store_true",
        help="Also rerun the pilot samplers from the search solutions",
    )
    p.add_argument("--out", type=Path, help="Keep numerical tables under a new directory")
    args = p.parse_args()
    if args.out is not None:
        args.out = args.out.resolve()
    if args.out is not None and args.out.exists():
        p.error("Choose a new --out directory")
    test()
    if not args.quick:
        if args.out is None:
            with tempfile.TemporaryDirectory() as d:
                execute(Path(d), args)
        else:
            execute(args.out, args)
    print("Verified", flush=True)
