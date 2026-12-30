"""Sensitivity test for astrometry without the photometric quietness or match cuts."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from measure import F, predict_features, compare, summary
from sample import mad, project, DESIGN


def al_sample(d):
    z = d.sort_values(["source_id", "t"]).reset_index(drop=True)
    X = z[DESIGN].values
    y = 1000 * z.eta.values
    v = []
    for j in z.groupby("source_id").indices.values():
        if len(j) < 35:
            continue
        for _ in range(2):
            a = project(X[j], y[j])
            j = j[np.abs(a - np.median(a)) <= 5 * max(mad(a), 20)]
            if len(j) < 35:
                break
        if len(j) < 35 or np.linalg.matrix_rank(X[j]) != 5:
            continue
        a = project(X[j], y[j])
        if mad(a) <= 600:
            v.append(pd.DataFrame({"ix": j, "AL": a}))
    z = (
        z.join(pd.concat(v).set_index("ix"), how="inner")
        .sort_values("t")
        .reset_index(drop=True)
    )
    z["passage"] = ((z.t.diff() > 120) | (z.fov.diff() != 0)).cumsum() - 1
    z["block"] = (z.t.diff() > 7 * 86400).cumsum()
    codes = pd.factorize(z.source_id, sort=True)[0]
    z["fold"] = np.random.default_rng(6549).permutation(codes.max() + 1)[codes] % 5
    assert not z.duplicated(["passage", "source_id"]).any()
    return z


if __name__ == "__main__":
    base, out = map(Path, sys.argv[1:3])
    data = {f: al_sample(pd.read_parquet(base / (f + "_al.parquet"))) for f in F}
    scores, _ = compare(
        data,
        {k: predict_features(v, al_only=True) for k, v in data.items()},
        al_only=True,
    )
    res = summary(scores)
    res.to_csv(out / "astrometry_only.csv", index=False, float_format="%.10g")
    print(res.query('model=="kernels"').round(4).to_string(index=False))
