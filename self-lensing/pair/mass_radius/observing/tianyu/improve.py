"""Tianyu power sensitivities after hypothetical external constraints.

Run python improve.py with simulate.py dependencies and the same lens grid.
No additional data or real constraints are applied. Within each fixed-radius
branch, rescale every projected noiseless draw's deviation from the branch mean
by a common factor, preserving cross-night correlations. This changes the
intrinsic variance by factor**2, without shifting either mean. We keep common
calibration and night-specific measurement noise unchanged. Scale zero retains
the fixedR branch means, distinct from the exact-geometry known simulation.

For each criterion report all passing intervals in ppm per five minutes over
0 to 5000 ppm using a dense grid and bracketing. NaN means none found.
The unit of both noise columns is ppm. Floor-only power means white noise is
zero. Critical values from the predictive distribution are conditional on the
stated model and cannot be calibrated in 5-sigma tails from data alone.
"""

from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import ndtr
from simulate import HERE, Event, calc, experiment, load, save


def main():
    table = pd.read_csv(HERE.parent / "results/front.csv")
    sel = table[table.priority.isin(["full", "pulse_only"])]
    models = [load("native"), load("inflated")]
    assert len(sel) == 7
    events = [Event(r, models) for r in sel.itertuples()]
    rows = []
    grid = np.r_[np.arange(0, 801, 5), np.geomspace(825, 5000, 24)]
    for red, common in [(100, 50), (50, 20)]:

        @lru_cache(None)
        def signals(white):
            return experiment(events, white, red, common)["fixedR"]

        for scale in (1.0, 0.50, 0.25, 0.0):

            @lru_cache(None)
            def compute(white):
                a, b, s = signals(white)
                x, y = [v.mean() + scale * (v - v.mean()) for v in (a, b)]
                result = calc(x, y, s, True)
                if scale == 0.0:
                    for k in (3, 5):
                        assert np.isclose(
                            result[f"power{k}_min"], ndtr(result["d"] - k)
                        )
                return result

            row = dict(
                n=len(events), case="fixedR", red=red, common=common, scale=scale
            )
            for k in (3, 5):
                key = f"power{k}_min"

                def g(white):
                    return compute(white)[key] - 0.95

                vals = np.array([g(v) for v in grid])
                passed = vals >= 0
                roots = [
                    brentq(g, grid[i], grid[i + 1])
                    for i in np.where(passed[1:] != passed[:-1])[0]
                ]
                assert not passed[-1]
                assert all(abs(g(q)) < 1e-7 for q in roots)
                bounds = ([0.0] if passed[0] else []) + roots
                assert len(bounds) % 2 == 0
                row.update(
                    {
                        f"max_white_p{k}": bounds[-1] if bounds else None,
                        f"intervals_p{k}": " | ".join(
                            f"{x:.3f}–{y:.3f}"
                            for x, y in zip(bounds[::2], bounds[1::2])
                        ),
                        f"power{k}_floor": compute(0.0)[key],
                        f"power{k}_best_grid": vals.max() + 0.95,
                        f"power{k}_400": compute(400.0)[key],
                    }
                )
            print(row, flush=True)
            rows.append(row)
    save(pd.DataFrame(rows), "improve")


if __name__ == "__main__":
    main()
