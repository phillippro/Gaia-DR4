"""Fixed-radius toy thresholds for dark spots outside an unspotted chord."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from sed import evaluate


def main():
    controls = pd.read_csv(here / "controls.csv")
    unbinned = controls.query("case=='reference' and side==0").iloc[0]
    theory = pd.read_csv(here / "bridge_finite.csv").query("drop_short==False")
    # Keep the WD and primary radii unchanged in this deliberately optimistic bound.
    # TESS flux ratio of a spotted region at equal area from the companion SED grid.
    T = 4403.0
    ratio = np.array([0.80, 0.85, 0.9])
    args = (T, 0.65, 11550.0, 0.0086, 1.07, 0.037, 138.5)
    f, w = evaluate(*args, return_flux=True)
    g, _ = evaluate(*args, return_flux=True, spot_area=1.0, spot_ratio=ratio)
    c = g[:, -2] / f[-2]
    out = []
    for r in theory.itertuples():
        for kind, measured, model in [
            ("image", r.measured_window_ppm, r.window_50),
            ("aperture", unbinned.peak_ppm, r.intrinsic_50),
        ]:
            dark = 1 - model / measured
            row = dict(
                case=r.radius_case,
                statistic=kind,
                measured_ppm=measured,
                model_ppm=model,
                darkest_min_area=dark,
            )
            for q, k in zip(ratio, c):
                row[f"contrast_{round(100 * q)}"] = k
                row[f"min_area_{round(100 * q)}"] = dark / (1.0 - k)
            out.append(row)
    d = pd.DataFrame(out)
    print(d.round(3).to_string(index=False))
    d.to_csv(here / "spots.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
