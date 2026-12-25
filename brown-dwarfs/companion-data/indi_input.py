"""Reuse the exact public Gaia visit selection and model in ../../epsilon-indi."""
import json
import sys
from pathlib import Path

from inventory import sha

parent = Path("../../epsilon-indi")
sys.path.insert(0, str(parent.resolve()))
import indi_data

g = indi_data.visits(indi_data.read_gaia(parent / "observed"))
assert len(g) == 102
g.to_csv("input/indi_gaia.csv", index=False)
files = [parent / p for p in ["indi_data.py", "indi_model.py", "satellite.py"]] + [
    parent / "observed" / f"{k}_{s}.csv" for k in ["ccd", "epoch"] for s in indi_data.IDS.values()
]
Path("input/indi_provenance.json").write_text(
    json.dumps({str(p): sha(p) for p in files}, indent=2) + "\n"
)
