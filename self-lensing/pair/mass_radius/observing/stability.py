"""If UV eclipsed fractions differ between visits, independent uniform priors."""

import pandas as pd
import numpy as np
from scipy.special import ndtr
from hst import use, SETUP, TAGS, out
from uv_origin import test


def prediction(t, mode, step):
    d = use(t, mode)
    x = np.arange(-0.25, 1.25, step) + step / 2
    m = []
    for b, s in zip(SETUP, [0.0165, 0.0126]):
        r = d[b + "_depth"].to_numpy()[:, None]
        k = (d[b + "_extra"] / d[b + "_total"]).to_numpy()[:, None]
        u = (x[None, :] - r) / s
        y = (ndtr(u) - ndtr(u - k / s)) / np.maximum(k, 1.0e-8)
        mask = k[:, 0] < 1.0e-8
        y[mask] = np.exp(-0.5 * u[mask] ** 2) / (np.sqrt(2 * np.pi) * s)
        m.append(y / y.sum(1, keepdims=True))
    return m[0].T @ m[1] / len(d)


if __name__ == "__main__":
    rows = []
    for m in ["posterior", "fixedR"]:
        for s in [0.004, 0.002]:
            rows.append(
                dict(mode=m, step=s, **test(*(prediction(t, m, s) for t in TAGS)))
            )
    tbl = pd.DataFrame(rows)
    tbl.to_csv(out / "stability.csv", index=False, float_format="%.9g")
    print(tbl.round(4).to_string(index=False))
