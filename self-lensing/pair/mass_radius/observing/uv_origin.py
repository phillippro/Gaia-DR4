"""Eclipse attribution sensitivity, for two scheduled visits in different bands.
Integrate a uniform prior on the fraction of extra UV also eclipsed. These are
scenarios, not evidence from actual HST observations.
"""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr
from hst import out, TAGS, SETUP, use


def density(tag, mode, origin, errors, step):
    d = use(tag, mode)
    t = (np.arange(120) + 0.5) / 120
    columns = []
    for band in SETUP:
        f = d[band + "_depth"].values
        g = (d[band + "_extra"] / d[band + "_total"]).values
        if origin == "uniform":
            columns.append((f[:, None] + g[:, None] * t).ravel())
        else:
            columns.append(f + float(origin) * g)
    edges = np.arange(-0.50, 1.5 + step / 2, step)
    count = np.histogram2d(*columns, bins=edges)[0]
    p = gaussian_filter(
        count, sigma=np.array(errors) / step, mode="constant", truncate=9
    )
    return p / p.sum()


def test(p, q):
    # LR critical regions integrated under both prior-predictive distributions.
    i = np.argsort(np.log(p.ravel() + 1e-280) - np.log(q.ravel() + 1e-280))
    a, b = p.ravel()[i], q.ravel()[i]
    m = a > b
    r = dict(
        balanced_acc=0.5 * np.maximum(a, b).sum(),
        acc_compact=a[m].sum(),
        acc_large=b[~m].sum(),
    )
    for k in [3, 5]:
        alpha = ndtr(-k)
        r[f"power{k}"] = min(
            a[::-1][np.cumsum(b[::-1]) <= alpha].sum(), b[np.cumsum(a) <= alpha].sum()
        )
    return r


def run():
    rows = []
    for mode in ["fixedR", "posterior"]:
        for origin in ["0", "uniform", "1"]:
            for errors in [(0.0165, 0.0126), (0.0384, 0.0369)]:
                for step in [0.004, 0.002]:
                    a, b = (density(tag, mode, origin, errors, step) for tag in TAGS)
                    for name, x, y in [
                        ("F150LP", a.sum(1), b.sum(1)),
                        ("F225W", a.sum(0), b.sum(0)),
                        ("both", a, b),
                    ]:
                        rows.append(
                            dict(
                                mode=mode,
                                blocked=origin,
                                sigF=errors[0],
                                sigN=errors[1],
                                step=step,
                                band=name,
                                **test(x, y),
                            )
                        )
    t = pd.DataFrame(rows)
    t.to_csv(out / "origin.csv", index=False, float_format="%.8g")
    print(
        t.query('step==.002 and mode=="posterior" and sigF==.0165')
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
