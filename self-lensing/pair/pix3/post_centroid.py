"""Assess B's phase-background tails using the independent centroid sensitivity mask."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation as mad

from centroid_check import clean
from difference import DIR, OUT, Stamp, prepare
from physical import run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("posterior_dir", type=Path)
    args = parser.parse_args()
    sectors = []
    rng = np.random.default_rng(112359)
    blank = np.zeros(30000)
    den = 0
    for sec in pd.read_csv(DIR / "mast_coverage.csv").query("target=='B'").sector:
        a = Stamp("B", int(sec))
        a.fit_prf()
        clean(a)
        _, _, d = prepare(a)
        if d is None:
            continue
        sectors.append((a, d))
        t = a.templates([0, 0])[0]
        m = t @ d["W"]
        m /= mad(d["off"] @ m / np.sqrt(m @ t), scale="normal") ** 2
        den += m @ t
        shifts = rng.integers(0, len(d["off"]), len(blank))
        blank += d["off"][shifts] @ m
    blank /= np.sqrt(den)
    ref = pd.read_csv(OUT / "centroid_check.csv").set_index("target").loc["B"]
    np.testing.assert_allclose(ref.max_wrong, blank.max(), atol=1e-7)
    cal = SimpleNamespace(
        nominal_z=ref.z, threshold_p01=np.quantile(blank[:15000], 0.99)
    )
    summary = []
    for file in sorted(args.posterior_dir.glob("posterior_B*.csv.gz")):
        tag = file.name.split(".")[0].split("_")[-1]
        result, _ = run(tag, pd.read_csv(file), sectors, cal)
        result["n_cleaned"] = int(ref.n_rejected)
        result["calibration_check"] = np.mean(blank[15000:] >= cal.threshold_p01)
        summary.append(result)
    pd.DataFrame(summary).to_csv(
        OUT / "physical_centroid.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    main()
