"""Paired model tests, checks against independent passage sums and target isolation tests."""

import sys
from pathlib import Path
import pandas as pd
import numpy as np
from measure import (
    F,
    CHANNELS,
    bootweights,
    datasets,
    covariance,
    predict_features,
    xyz,
)


def contrasts(out):
    e = pd.read_csv(out / "episodes.csv")
    rows = []
    for channel, group in e.groupby("channel"):
        s = group.pivot(index=["field", "block"], columns="model", values="post2")
        w = bootweights(s.groupby(level=0).size())
        y = (
            group[group.model == "kernels"]
            .set_index(["field", "block"])
            .y2.reindex(s.index)
            .to_numpy()
        )
        for key in ["pass", "colour", "shuffle"]:
            u = s[key].to_numpy()
            v = s.kernels.to_numpy()
            b = 100 * (np.sqrt((w @ u) / (w @ y)) - np.sqrt((w @ v) / (w @ y)))
            rows.append(
                dict(
                    channel=channel,
                    comparison="kernels minus " + key,
                    unit="pp RMS reduction",
                    diff=100
                    * (np.sqrt(u.sum() / y.sum()) - np.sqrt(v.sum() / y.sum())),
                    lo=np.percentile(b, 2.5),
                    hi=np.percentile(b, 97.5),
                )
            )
    return rows


def checks(data, out):
    rows = contrasts(out)
    sums = []
    for field, d in data.items():
        assert not d.duplicated(["passage", "source_id"]).any()
        assert (d.groupby("passage").fov.nunique() == 1).all()
        assert d.groupby("source_id").fold.nunique().max() == 1
        assert (
            d.groupby("passage").t.max() - d.groupby("passage").t.min()
        ).max() < 61.0
        # Force both channels of one withheld fold to arbitrary values on a fixed mask.
        q = d[d.source_id.isin(d.source_id.unique()[:160])].reset_index(drop=True)
        held = q.fold == 2
        before = predict_features(q)
        q.loc[held, "AL"] += 1.0e5 * np.sin(q.loc[held, "t"])
        q.loc[held, "G"] += 99 * np.cos(q.loc[held, "t"])
        after = predict_features(q)
        assert np.allclose(before[held], after[held], rtol=0, atol=1.0e-10)
        # Independent aggregation using full passage matrices (including both directions).
        z = (
            d[CHANNELS].values
            - d.groupby("source_id")[CHANNELS].transform("mean").values
        )
        sky = xyz(d)
        s = np.zeros(3)
        for ix in d.groupby("passage").indices.values():
            mask = sky[ix] @ sky[ix].T < np.cos(np.deg2rad(10 / 3600))
            s += 0.5 * np.r_[mask.sum(), np.diag(z[ix].T @ mask @ z[ix])]
        stat, ns = covariance(d)
        assert np.allclose(s, stat[:, -3, :3].sum(0))
        sums.append(stat)
    M = np.concatenate(sums)
    w = bootweights([len(u) for u in sums])
    offset = dict(zip(ns, np.cumsum([0] + list(ns.values()))[:-1]))
    for j, ch in enumerate(CHANNELS, 1):
        for kind, endpoints in [
            ("near-far", (-2, -1)),
            ("sky", (offset["sky"], offset["sky"] + 5)),
            ("time", (offset["time"], offset["time"] + 5)),
            ("ac", (offset["ac"], offset["ac"] + 5)),
        ]:

            def val(k):
                a = M[:, k]
                return (a[:, j].sum() / a[:, 0].sum(), (w @ a[:, j]) / (w @ a[:, 0]))

            x, b = val(endpoints[0])
            y, c = val(endpoints[1])
            rows.append(
                dict(
                    channel=ch,
                    comparison=kind,
                    unit="uas2" if j == 1 else "mmag2",
                    diff=x - y,
                    lo=np.percentile(b - c, 2.5),
                    hi=np.percentile(b - c, 97.5),
                )
            )
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))
    df.to_csv(out / "contrasts.csv", index=False, float_format="%.10g")
    print(
        "Cross-source pair counts, products, FoV, visit duration and fold isolation passed."
    )


if __name__ == "__main__":
    checks(datasets(Path(sys.argv[1])), Path(sys.argv[2]))
