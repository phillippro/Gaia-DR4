"""Require the same five upstream sources used in the published calculation."""
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
# A local snapshot lets older, modified worktrees run without a merge.
if not (ROOT / "solar_population.py").exists() and (HERE / ".parent").is_dir():
    ROOT = HERE / ".parent"


def verify(directory=ROOT):
    for line in (HERE / "inputs.sha256").read_text().splitlines():
        digest, name = line.split()
        path = directory / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Upstream input changed: {path}. See analysis/README.md.")


verify()
sys.path.insert(0, str(ROOT))
import solar_population as pairs
import population as transits

sys.path.pop(0)
