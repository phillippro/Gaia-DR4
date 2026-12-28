"""Rebuild the six figures and seven-page note from the public tables in a new directory."""
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="new directory to create")
    args = parser.parse_args()
    out = args.destination.resolve()
    if out.exists():
        parser.error("Choose a destination that does not exist.")
    with tempfile.TemporaryDirectory() as scratch:
        tmp = Path(scratch)
        for folder in ("code", "data", "results"):
            (tmp/folder).mkdir()
        for mod in ("disks", "shared", "figures", "report"):
            shutil.copyfile(ROOT/"code"/(mod+".py"), tmp/"code"/(mod+".py"))
        shutil.copyfile(ROOT/"data/luminosities.csv", tmp/"data/luminosities.csv")
        for name in ("amplitudes", "held_out", "profiles", "predictive_bins", "host_bins",
                     "mass_examples", "power_window_stress", "low_recovery", "intact_lines",
                     "second_recovery", "cls_replay_summary"):
            shutil.copyfile(ROOT/"results"/(name+".csv"), tmp/"results"/(name+".csv"))
        env = dict(os.environ, MPLBACKEND="Agg")
        for k in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                  "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            env[k] = "1"
        for mod in ("disks", "figures", "report"):
            subprocess.run([sys.executable, "-B", "code/"+mod+".py"], cwd=tmp, env=env, check=True)
        out.mkdir(parents=True, exist_ok=False)
        shutil.copytree(tmp/"figures", out/"figures")
        shutil.copytree(tmp/"output", out/"output")
        print("Rendered figures and report in", out)


if __name__ == "__main__":
    main()
