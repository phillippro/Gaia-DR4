"""Calibrate fixed-inclination tests separately from the no-planet null."""
import argparse
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from calibrate import write_table
from orbit import INCL, NODE, Search, coefficients, read_epoch


def upper_bound(fit, outer, inc, observed):
    """Conservative tail bound uniform in the true node, for matched Gaussian noise.

    The restricted fit can always use the nearest grid node. Its loss relative
    to the unrestricted fit cannot exceed the squared distance to that node in
    the 4-D projected space. Bound the off-grid mismatch plus the projected
    outer signal by the triangle inequality.
    """
    row, = np.flatnonzero(INCL == inc)
    axes = fit.points[row, [0, 45]]  # node 0 and 90 degrees
    step = np.deg2rad(NODE[1]-NODE[0])
    radius = 2*np.sin(step/4)*np.linalg.norm(axes, ord=2)
    bias = radius + np.linalg.norm(fit.compress @ outer)
    # If ||noise + bias|| >= sqrt(observed), the noise norm must reach
    # sqrt(observed) - bias. Use the central survival function for tiny tails.
    return chi2.sf(max(0, np.sqrt(observed) - bias)**2, 4)


def run(d, seed=411390, per_bin=10000):
    bounds, edge = [], []
    rng = np.random.default_rng(seed)
    Z = d.basis()
    for label, floor, shared in [("independent30", 30, False), ("shared30", 30, True),
                                 ("independent60", 60, False), ("independent100", 100, False)]:
        fit = Search(d.X, Z, d.covariance(floor, shared))
        r = fit.profile(d.y)[0]
        for inc, key in [(6.5, "penalty_6p5"), (173.5, "penalty_173p5")]:
            bounds.append(dict(case=label, i_deg=inc, penalty=r[key],
                               tail_upper_bound=upper_bound(fit, d.outer, inc, r[key])))
        if floor != 30:
            continue
        # Under matched Gaussian noise, the four projected components are iid N(0,1).
        bins = []
        for low in range(0, 360, 30):
            nodes = rng.uniform(low, low+30, per_bin)
            b = rng.standard_normal((per_bin, 4)) + fit.compress @ d.outer
            b += coefficients(90, nodes) @ (fit.compress @ Z).T
            bins.append(fit.nearest(b, 90)[-1])
        for j, delta in enumerate(bins + [np.concatenate(bins)]):
            count = np.count_nonzero(delta >= r["penalty_90"])
            edge.append(dict(case=label, node_start_deg=30*j if j < 12 else "all",
                             trials=len(delta), observed=r["penalty_90"], exceedances=count,
                             rate=count/len(delta), delta95=np.quantile(delta, .95)))
    return bounds, edge


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", type=Path, default=Path("work/epoch.xml"))
    parser.add_argument("--out", type=Path, default=Path("work/run"))
    args = parser.parse_args()
    bound, edgeon = run(read_epoch(args.epoch))
    args.out.mkdir(exist_ok=True, parents=True)
    write_table(args.out / "bounds.tsv", bound)
    write_table(args.out / "edgeon.tsv", edgeon)
