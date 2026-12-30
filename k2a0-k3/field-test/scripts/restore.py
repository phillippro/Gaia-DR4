"""Set up the existing model in a scratch directory, and unpack only numeric checkpoints."""
import argparse
import json
from pathlib import Path
import shutil
import zipfile

import numpy as np

root = Path(__file__).resolve().parents[1]
source = root.parent / "nbody"
args = argparse.ArgumentParser()
args.add_argument("--check", action="store_true", help="restore all frozen arrays for a short replay")
check = args.parse_args().check
six = root / "work/six"
alias = root / "work/alias"
for folder in (six, alias, root / "results/fits"):
    folder.mkdir(parents=True, exist_ok=True)

for name in ("model.py", "tree.cpp", "al.dat", "rv.dat", "apogee.csv"):
    shutil.copyfile(source / "six" / name, six / name)
shutil.copyfile(source / "alias/calibrated.csv", alias / "calibrated.csv")
initial = json.loads((source / "six/initial.json").read_text())
for name, data in initial.items():
    if name != Path(name).name:
        raise ValueError(name)
    np.save(six / name, data, allow_pickle=False)
data = json.loads((source / "six/inputs.json").read_text())
np.savez(six / "data.npz", **{k: np.asarray(v) for k, v in data.items()})

with zipfile.ZipFile(root / "checkpoints.zip") as bundle:
    names = bundle.namelist()
    if len(set(names)) != 177 or len(names) != 177:
        raise ValueError("Expected 144 fits, 27 scan products and 6 tangent designs")
    for name in names:
        rel = Path(name)
        if str(rel.parent) not in {"results", "results/fits", "work/alias"} or rel.suffix != ".npz":
            raise ValueError(name)
        if not check and rel.parent != Path("work/alias"):
            continue
        target = root / rel
        payload = bundle.read(name)
        if target.exists() and target.read_bytes() != payload:
            raise RuntimeError(f"Existing fit differs at {target}. Run --check in a clean copy.")
        if not target.exists():
            target.write_bytes(payload)
print("Restored the field calibration inputs" + (" and archived solutions" if check else ""))
