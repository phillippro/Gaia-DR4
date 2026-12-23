"""Forecast-only predictions paired with two linear statistics on identical windows.
The additive residual bootstrap reuses actual per-sector control measurements.
It is conditional on the sampling, stationarity and the calibrated image response.
"""

from pathlib import Path
import argparse
from bridge import stamps, prepare, geometry, train, event, here, pair, exact_projection
import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation as mad


def run(raw):
    rng = np.random.default_rng(48311)
    inputs = [(a, prepare(a)[2]) for a in stamps(raw)]
    df = pd.read_csv(here.parent / "results/forecast.csv.gz")
    records = []
    for drop in (False, True):
        base = np.zeros((30000, 2))
        off = np.zeros(2)
        denom = 0.0
        model = np.zeros(len(df))
        for a, d in inputs:
            if d is None:
                continue
            n, wgt, t, exp, w, blank = geometry(a, d, drop)
            centers = np.array(d["centers"])
            if drop and a.s == 72:
                centers = centers[centers > 3270]

            def summ(delta):
                ix, m, _ = train(a, [event(a, x + delta)[0] for x in centers])
                return (m @ a.flux[ix]) * 1e6 / a.dilution

            null = np.c_[blank, [summ(y) * wgt for y in d["offsets"]]]
            base += null[rng.integers(len(null), size=len(base))]
            off += np.array([n, summ(0) * wgt])
            denom += wgt
            model += exact_projection(t, exp, w, df) * df.peak_phys.to_numpy()
        base /= denom
        off /= denom
        model /= denom
        theory = rng.choice(model, len(base))
        for label, y, background, pred, central in [
            ("pixel", off[0], base[:, 0], theory, model),
            ("aperture", off[1], base[:, 1], theory, model),
            (
                "difference",
                off[0] - off[1],
                base[:, 0] - base[:, 1],
                0 * theory,
                np.zeros(len(model)),
            ),
        ]:
            val = background + pred
            p = np.mean(val >= y)
            records.append(
                dict(
                    drop_short=drop,
                    channel=label,
                    measured=y,
                    empirical_mad=mad(background, scale="normal"),
                    blank_median=np.median(background),
                    prediction=np.median(central),
                    p16=np.quantile(central, 0.16),
                    p84=np.quantile(central, 0.84),
                    combined16=np.quantile(val, 0.16),
                    combined84=np.quantile(val, 0.84),
                    tail_plus=p,
                    tail_two=np.mean(
                        abs(val - np.median(val)) >= abs(y - np.median(val))
                    ),
                    corr=np.corrcoef(base.T)[0, 1],
                )
            )
    tab = pd.DataFrame(records)
    print(tab.round(4).to_string(index=False))
    tab.to_csv(here / "paired.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, default=pair / "pix3/raw")
    run(p.parse_args().raw)
