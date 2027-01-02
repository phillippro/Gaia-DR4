"""Rebuild the Letter and its analysis from the bundled visit measurements, offline.

The manuscript prose is hand-edited. Rebuilding checks its numerical statements
and table against the computed results. It never replaces the TeX source.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def run(script, *args, save_as=None):
    print("\nRunning", script, flush=True)
    cmd = [sys.executable, "-B", "-u", script, *args]
    if save_as:
        result = subprocess.check_output(cmd, cwd=ROOT)
        (ROOT / save_as).write_bytes(result)
    else:
        subprocess.run(cmd, cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--paper-only",
        action="store_true",
        help="Build the Letter from existing result tables and figures.",
    )
    group.add_argument(
        "--verify-only",
        action="store_true",
        help="Check the bundled numerical results, figures and deliverables.",
    )
    group.add_argument(
        "--analysis-only",
        action="store_true",
        help="Regenerate all science tables and vector figures, without starting TeX.",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        choices=range(1, 9),
        default=2,
        help="Parallel workers for the injection run only.",
    )
    parser.add_argument(
        "--draft", action="store_true",
        help="Warn about the abstract length while verifying a working draft.",
    )
    opts = parser.parse_args()
    paper_flags = ["--draft"] if opts.draft else []
    for key in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        os.environ[key] = "1"
    if not opts.paper_only and not opts.verify_only:
        for name in [
            "select_stars",
            "counts",
            "measure",
            "summarize",
            "check_tracks",
            "nuisance",
            "robustness",
            "cases",
            "gradient",
            "sky_check",
        ]:
            run("uniform/" + name + ".py")
        run("community/worked_example.py", save_as="uniform/results/worked_example.json")
        run("extension/geometry.py")
        run("extension/tau_budget.py")
        run("extension/paired.py", "--jobs", str(opts.jobs))
        run("extension/summarize_search.py")
        run("extension/targets.py")
        run("extension/validate.py")
        run("extension/check_width.py", "--jobs", str(opts.jobs))
        run("extension/sign_selection.py")
        run("uniform/figures.py")
    if not opts.verify_only:
        run("support/package.py")
    if opts.analysis_only:
        return
    if not opts.verify_only:
        run("checks/count_words.py", *paper_flags)
        run("build.py")
    run("community/test_gaia_al.py")
    run("community/quickstart.py", "--self-test")
    run("checks/verify.py", *paper_flags)


if __name__ == "__main__":
    main()
