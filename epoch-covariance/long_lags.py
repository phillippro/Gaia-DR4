"""Cross-source AL and G covariance on repeat visits by the same Gaia telescope."""

from pathlib import Path
import numpy as np
import pandas as pd
import sys
from measure import CHANNELS, F, datasets, xyz, bootweights

EDGES = np.array([0.0, 0.5, 2.0, 7.0, 30.0, 90.0, 180.0, 365.25, 730.5, 2200.0])


def reduce_field(d):
    # Sum all distinct cross-source pairs by matrix products, excluding separations < 10".
    s = d.drop_duplicates("source_id").sort_values("source_id")
    v = xyz(s)
    pairs = (v @ v.T < np.cos(np.deg2rad(10 / 3600))).astype(float)
    assert not np.diag(pairs).any()
    m = d.groupby("passage").agg(
        time=("t", "median"), field=("fov", "first"), episode=("block", "first")
    )
    i, j = np.triu_indices(len(m), 1)
    sel = m.field.values[i] == m.field.values[j]
    i, j = i[sel], j[sel]
    dt = (m.time.values[j] - m.time.values[i]) / 86400
    a, b = m.episode.values[i], m.episode.values[j]
    nb = d.block.nunique()
    res = np.zeros((len(EDGES) - 1, nb, nb, 4))
    x = d[CHANNELS] - d.groupby("source_id")[CHANNELS].transform("mean")
    for k, w in enumerate([np.ones(len(d)), x.AL, x.G]):
        A = np.zeros((len(m), len(s)))
        A[d.passage.to_numpy(), pd.factorize(d.source_id, sort=True)[0]] = w
        y = (A @ pairs @ A.T)[i, j]
        for idx in range(len(EDGES) - 1):
            use = (dt >= EDGES[idx]) & (dt < EDGES[idx + 1])
            np.add.at(res[idx, :, :, k], (a[use], b[use]), y[use])
            if k == 0:
                np.add.at(res[idx, :, :, 3], (a[use], b[use]), (y[use] > 0).astype(int))
    return res


def main(base, out):
    arrays = {k: reduce_field(d) for k, d in datasets(base).items()}
    summary = []
    for f in F + ["Both"]:
        z = [v for k, v in arrays.items() if f in (k, "Both")]
        sizes = [v.shape[1] for v in z]
        w = bootweights(sizes)
        for lag, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
            m = sum(v[lag].sum((0, 1)) for v in z)
            if not m[0]:
                continue
            boot = 0
            for q, sub in zip(z, np.split(w, np.cumsum(sizes[:-1]), axis=1)):
                M = q[lag]
                # Pairs spanning two episodes use the product of their multiplicities.
                # Use a single multiplicity for within-episode pairs.
                ii, jj = np.nonzero(M[:, :, 0])
                weight = sub[:, ii] * np.where((ii == jj)[None, :], 1, sub[:, jj])
                boot = boot + weight @ M[ii, jj, :3]
            row = dict(
                field=f,
                days_lo=lo,
                days_hi=hi,
                passage_pairs=int(m[3]),
                pairs=int(m[0]),
            )
            for k, ch in enumerate(CHANNELS, 1):
                row[ch + "_cov"] = m[k] / m[0]
                row[ch + "_lo"], row[ch + "_hi"] = np.percentile(
                    boot[boot[:, 0] > 0, k] / boot[boot[:, 0] > 0, 0], [2.5, 97.5]
                )
            summary.append(row)
    df = pd.DataFrame(summary)
    df.to_csv(out / "revisits.csv", index=False, float_format="%.10g")
    print(df.query('field=="Both"').round(4).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
