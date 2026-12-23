"""Compare two readers after sorting each by transit ID. Ignore invalid CCD cells."""

import argparse
from pathlib import Path

import numpy as np


def compare(a, b):
    with np.load(a) as x, np.load(b) as y:
        ix = x["tid"].argsort()
        iy = y["tid"].argsort()
        assert np.unique(x["tid"]).size == len(ix), a.name
        for key in ["tid", "good", "flags"]:
            np.testing.assert_array_equal(x[key][ix], y[key][iy])
        for key in ["mag", "extra"]:
            np.testing.assert_allclose(x[key], y[key], rtol=1e-6, equal_nan=True)
        mask = x["good"][ix]
        for key in ["flux", "err", "t"]:
            np.testing.assert_allclose(
                x[key][ix][mask],
                y[key][iy][mask],
                rtol=0 if key == "t" else 2e-6,
                atol=1e-8,
            )
        return len(ix), int(mask.sum())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    args = p.parse_args()
    matched = 0
    for a in sorted(args.first.glob("*.npz")):
        b = args.second / a.name
        if b.exists():
            print(a.stem, *compare(a, b))
            matched += 1
    if matched == 0:
        raise RuntimeError("No common sources")
    print("Verified", matched, "sources")
