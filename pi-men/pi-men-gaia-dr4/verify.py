"""Verify the archived inputs and optionally compare the pilot outputs."""

import argparse
import hashlib
from pathlib import Path
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--results", action="store_true")
args = parser.parse_args()
for line in Path("SHA256SUMS").read_text().splitlines():
    digest, filename = line.split()
    if hashlib.sha256(Path(filename).read_bytes()).hexdigest() != digest:
        raise SystemExit(f"Input checksum mismatch: {filename}")
print("All five archived inputs verified.")
if args.results:
    for filename, column in [("tests.csv", 1), ("blocks.csv", 3), ("transits.csv", 4)]:

        def read(path):
            return np.loadtxt(path, delimiter=",", skiprows=1, usecols=column)

        np.testing.assert_allclose(
            read(filename), read(Path("reference") / filename), atol=0.01, rtol=0
        )
        print(f"{filename}: inclinations reproduced within 0.01 degrees.")
