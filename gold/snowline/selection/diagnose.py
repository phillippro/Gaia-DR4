"""Display which fitted-period bins drive absolute model lack of fit."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import xlogy

from audit import GROUPS, OUTPUT, write, require
from model import NBIN, PERIOD_EDGES, Response, selected, observed_counts, LAW
from power import Search, divide


def cells(d):
    y = observed_counts(True)
    tr, ca, te = [Response(z, 6) for z in divide(d, "block")]
    engine = Search(tr)
    s, best, models = engine.observed(y)
    p = engine.p[s["best"][0]].reshape(6, NBIN)
    freq = y.sum(axis=1)
    edges = np.r_[0.0, PERIOD_EDGES, np.inf]
    out = []
    for name, prob in [
        ("best_training", p),
        ("best_validation", te.prob(best)),
        ("smooth", te.prob(LAW["flat"])),
        ("linear_x2", te.prob(LAW["linear_x2"])),
        ("fixed_1400_x2", te.prob(LAW["period_1400_x2"])),
    ]:
        fitted = freq[:, None] * prob
        require(np.allclose(fitted.sum(axis=1), freq), "Incorrectly normalized model")
        for i in range(6):
            for k in range(NBIN):
                obs = float(y[i, k])
                pred = fitted[i, k]
                dev = 2 * (xlogy(obs, obs) - xlogy(obs, pred) - obs + pred)
                out.append(
                    dict(
                        model=name,
                        group=GROUPS[i // 2],
                        sensitivity=("lower", "upper")[i % 2],
                        bin=k,
                        lo_days=edges[k],
                        hi_days=edges[k + 1],
                        observed=y[i, k],
                        predicted=pred,
                        signed_residual=np.sign(obs - pred) * np.sqrt(max(0.0, dev)),
                        deviance=dev,
                    )
                )
    a = pd.DataFrame(out)
    require(
        np.isclose(a.loc[a.model.eq("best_training"), "deviance"].sum(), s["deviance"][0]),
        "Deviance partition mismatch",
    )
    g = (
        a.groupby(["model", "bin", "lo_days", "hi_days"])[["observed", "predicted"]]
        .sum()
        .reset_index()
    )
    return a, g


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    a, g = cells(selected("target", split=True))
    write(a, "cell_diagnostics", args.out)
    write(g, "period_diagnostics", args.out)
    print(g[g.model.eq("best_training")].to_string(index=False))
