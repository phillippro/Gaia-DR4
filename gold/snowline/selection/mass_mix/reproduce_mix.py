"""Rebuild the mixture inputs and results under a new output directory."""
import argparse
import os
from pathlib import Path
import tempfile
import unittest

for key in (
    "VECLIB_MAXIMUM_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
import components
import compare
import concave
import resample
import influence
import sky
import tails
from reproduce import hash_check

BASE = components.HERE.parent
REFERENCE = components.OUTPUT


def check(out):
    names = sorted(x.name for x in REFERENCE.glob("*.tsv"))
    if names != sorted(x.name for x in out.glob("*.tsv")):
        raise ValueError("Products changed")
    exact = 0
    for name in names:
        a, b = out / name, REFERENCE / name
        if a.read_bytes() == b.read_bytes():
            exact += 1
            continue
        r, s = (pd.read_table(v, low_memory=False) for v in (a, b))
        # Different optimizers can take different steps or satisfy a tighter certificate.
        for col in ("gap", "evaluations"):
            if col not in r:
                continue
            if col == "gap" and not r[col].between(0.0, 2.0e-5).all():
                raise ValueError("Uncertified fit")
            if col == "evaluations" and not r[col].gt(0.0).all():
                raise ValueError("Empty search")
            r, s = r.drop(columns=col), s.drop(columns=col)
        for col in r:
            if r[col].dtype.kind != "f" and s[col].dtype.kind != "f":
                pd.testing.assert_series_equal(r[col], s[col], check_exact=True)
        pd.testing.assert_frame_equal(r, s, rtol=1.0e-6, atol=2.0e-5)
        print("Numerical match", name, flush=True)
    print(len(names), "tables matched,", exact, "byte-identical", flush=True)


def execute(out, quick=False, scipy=False):
    hash_check(BASE / "inputs")
    hash_check(BASE / "results")
    hash_check(REFERENCE)
    out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "normalized.npz"
        components.build(path)
        data = components.load(path)
        os.environ["SNOW_MIX_CACHE"] = str(path)
        suite = unittest.defaultTestLoader.loadTestsFromName("test_mixture")
        if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
            raise RuntimeError("Mixture tests failed")
        if quick:
            return
        tails.run(out)
        compare.calculate(data, out)
        solver = None if scipy else concave.compile_solver(tmp)
        influence.run(data, out, solver)
        resample.run(data, out, solver=solver)
        sky.run(data, out, solver)
        check(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="Use a new directory")
    p.add_argument(
        "--quick", action="store_true", help="Verify, recompute the inputs and run the tests"
    )
    p.add_argument("--scipy", action="store_true", help="Use SciPy for all refits")
    a = p.parse_args()
    if a.out is not None and a.out.exists():
        p.error("Choose a new --out")
    with tempfile.TemporaryDirectory() as work:
        execute(a.out or Path(work) / "recomputed", a.quick, a.scipy)
