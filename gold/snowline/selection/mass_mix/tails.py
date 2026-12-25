"""Conservatively summarize validation tails from the earlier single-peak simulations."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

from components import HERE, OUTPUT, write, require

SOURCE = HERE.parent / "results"


def upper(k, n, alpha):
    """One-sided exact binomial upper endpoint, including degenerate samples."""
    k, n = np.broadcast_arrays(k, n)
    ok = (k >= 0) & (k <= n) & (n > 0) & (np.floor(k) == k) & (np.floor(n) == n)
    if not ok.all() or not 0.0 < alpha < 1.0:
        raise ValueError("Bad binomial input")
    return np.where(k < n, beta.isf(alpha, k + 1, np.maximum(1, n - k)), 1.0)


def run(out, source=SOURCE):
    a = pd.read_table(source / "peak_stress_checks.tsv")
    ref = pd.read_table(source / "peak_stress.tsv")
    keys = "case noise eccentricity twins height width".split()
    require(not a.duplicated(keys + ["trend"]).any() and len(a) == 840, "Invalid simulation grid")
    require(len(ref) == 210 and ref.replicates.eq(2048).all(), "Changed simulation size")
    np.testing.assert_allclose(a.val_tail, (1 + a.val_exceed) / (1 + a.replicates), atol=1.0e-11)
    a["sim_upper"] = upper(a.val_exceed, a.replicates, 0.05 / len(a))
    m = a.groupby(keys, as_index=False).agg(
        max_tail=("val_tail", "max"),
        max_upper=("sim_upper", "max"),
        worst_rate=("error", "max"),
        backgrounds=("trend", "nunique"),
    )
    m = m.merge(
        ref[keys + ["largest_tail", "crosses", "worst_rejection"]], on=keys, validate="one_to_one"
    )
    require(len(m) == 210 and m.backgrounds.eq(4).all(), "Lost settings")
    np.testing.assert_allclose(m.max_tail, m.largest_tail, atol=1.0e-12)
    np.testing.assert_allclose(m.worst_rate, m.worst_rejection, atol=1.0e-12)
    write(a, "tail_bounds", out)
    result = []
    for (case, height, width), v in m.groupby(["case", "height", "width"]):
        y = a[a.case.eq(case) & a.height.eq(height) & a.width.eq(width)]
        r = y.loc[y.val_exceed.idxmax()]
        result.append(
            dict(
                case=case,
                height=height,
                width=width,
                cases=len(v),
                laws=len(y),
                crossings=v.crosses.sum(),
                below5=(v.max_tail < 0.05).sum(),
                below5_upper=(v.max_upper < 0.05).sum(),
                peak_error=v.worst_rate.max(),
                min_max_tail=v.max_tail.min(),
                max_tail=v.max_tail.max(),
                upper=v.max_upper.max(),
                worst_count=r.val_exceed,
                n=r.replicates,
                noise=r.noise,
                prior=r.eccentricity,
                twins=r.twins,
                trend=r.trend,
            )
        )
    write(result, "envelopes", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    run(**vars(p.parse_args()))
