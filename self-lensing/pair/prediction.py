"""Use astrometry + RV + secondary occultation only for predicting the A front pulse."""

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from fit import Joint
from transit import out, root


def crosscheck():
    fit = Joint("A", 4)
    samples = [
        np.load(root / f"chains/chain_A4_{i}.npz")["chain"].astype(float)
        for i in range(2)
    ]
    y = np.concatenate(samples).reshape(-1, len(fit.active))[::4]
    v = fit.physical(y)
    o = fit.model(v)
    R = 6371.0 / 695700
    rows = []
    for lab, r0, s0 in [
        ("prior", 0.0, 0.0),
        ("UV_SED", 1.54, 0.07),
        ("occultation", 1.0, 0.08),
        ("compact", 0.76, 0.04),
    ]:
        weight = -0.5 * ((o[:, 17] / R - r0) / s0) ** 2 if s0 else np.zeros(len(y))
        w = np.exp(weight - logsumexp(weight))
        d, h = o[:, 21:23].T
        amp = o[:, 15] * 0.9958
        contrast = 1 - v[:, 13] + v[:, 13] * np.sqrt(np.clip(1 - o[:, 11] ** 2, 0, 1))
        ll = d * amp - 0.5 * h * amp**2
        lf = 0.5 * d**2 / (h + 2000**-2) - 0.5 * np.log1p(h * 2000**2)
        order = np.argsort(amp * contrast)
        pk = np.interp([0.16, 0.5, 0.84], np.cumsum(w[order]), (amp * contrast)[order])
        rows.append(
            [
                lab,
                r0,
                s0,
                1 / (w @ w),
                np.sum(w * (o[:, 11] < 1)),
                *pk,
                logsumexp(ll, b=w),
                logsumexp(lf, b=w),
            ]
        )
    tb = pd.DataFrame(
        rows,
        columns=[
            "radius_case",
            "mean_Re",
            "sigma_Re",
            "ess",
            "geom",
            "fraction16",
            "p50",
            "p84",
            "ln_predictive_phys_over_zero",
            "ln_predictive_free_over_zero",
        ],
    )
    tb.to_csv(out / "A_prediction.csv", index=False)
    print(tb.round(3).to_string(index=False))


if __name__ == "__main__":
    crosscheck()
