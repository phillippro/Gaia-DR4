"""Change only the occulting radius for S. All orbits, weather and noise remain paired."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analyse import estimate, load, D


def study(file):
    b1 = pd.read_csv(file)
    sim = np.load("network_draws_S.npz")
    ids = np.random.default_rng(20270108).choice(
        len(b1), len(sim["P"]), p=np.ones(len(b1)) / len(b1)
    )
    draw = b1.iloc[ids]
    np.testing.assert_allclose(draw.peak_phys, sim["peak"], rtol=1e-9)
    np.testing.assert_allclose(draw.tc, sim["tc"], rtol=1e-9)
    blocked = (
        1.0e6
        * (draw.R2 / draw.R1) ** 2
        * (1 - draw.u + draw.u * np.sqrt(1 - draw.b**2))
        / (1 - draw.u / 3)
    )
    pk = sim["peak"] + blocked.to_numpy()
    data = load("S", "base")
    for h, y in data.values():
        y[:, 1] *= (pk / sim["peak"])[:, None]
    out = pd.DataFrame(estimate("S", "base", data))
    out["signal"] = "point_same_B1_geometry"
    out["median_peak_ppm"] = np.median(pk)
    out.to_csv(D / "point_S.csv", float_format="%.10g", index=False)
    print(out[["budget", "p_repeat", "lo95", "hi95", "median_peak_ppm"]])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--south", type=Path, default=D.parents[2] / "pair/results/posterior_B1.csv.gz"
    )
    study(p.parse_args().south)
