"""Rebuild the pilot results in a new directory from the archived measurement subset."""
from pathlib import Path
from argparse import ArgumentParser
from shutil import copyfileobj, copy2
import subprocess
import sys
import zipfile

HERE = Path(__file__).resolve().parent
INPUTS = ("input/observed.zip", "input/contrasts.parquet", "input/ccd/02312.parquet",
          "input/ccd/2030.parquet", "ccd/selection.csv", "xp/xp_features.parquet")


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("archive", type=Path, help="Gaia_DR4_Calibration_Pilot.zip")
    ap.add_argument("output", type=Path, help="New working directory for derived data")
    args = ap.parse_args()
    out = args.output.resolve()
    with zipfile.ZipFile(args.archive) as arc:
        members = {f: "Gaia_DR4_Calibration_Pilot/" + f for f in INPUTS}
        missing = set(members.values()).difference(arc.namelist())
        if missing:
            ap.error(f"Not a complete calibration pilot archive. Missing {sorted(missing)}")
        out.mkdir(parents=True, exist_ok=False)
        for name, member in members.items():
            dest = out / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            with arc.open(member) as source, dest.open("wb") as target:
                copyfileobj(source, target)
    # The archive supplies data only. Run the source files from this checkout.
    for path in ["check.py", "paircontrol/paired.py", "paircontrol/persistent.py",
                 "paircontrol/check.py", "xp/xp_test.py", "xp/transit_test.py",
                 "ccd/analysis.py", "ccd/within.py", "transfer/transfer.py"]:
        dest = out / path
        dest.parent.mkdir(parents=True, exist_ok=True)
        copy2(HERE / path, dest)

    def run(folder, *argv):
        print(folder, *argv, flush=True)
        subprocess.run([sys.executable, "-B", *argv], cwd=out / folder, check=True)

    raw, pairs = "../input/observed.zip", "../input/contrasts.parquet"
    run("paircontrol", "paired.py", pairs)
    run("paircontrol", "persistent.py", raw)
    run("paircontrol", "check.py")
    run("xp", "xp_test.py")
    run("xp", "transit_test.py", raw)
    run("ccd", "analysis.py", "../input/ccd", pairs)
    run("ccd", "within.py")
    run("transfer", "transfer.py", raw)
    run(".", "check.py")


if __name__ == "__main__":
    main()
