"""Fixed, channel-matched residual sample. Errors in microarcseconds and millimagnitudes."""

from pathlib import Path
import numpy as np
import pandas as pd
import sys

DESIGN = ["s", "c", "ts", "tc", "pf"]


def project(X, Y):
    return Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]


def mad(y):
    return np.median(np.abs(y - np.median(y))) * 1.4826022185


def build(base, field, loose=False):
    a = (
        pd.read_parquet(base / (field + "_joined.parquet"))
        .sort_values(["source_id", "t"])
        .reset_index(drop=True)
    )
    X = a[DESIGN].to_numpy()
    assert np.isfinite(X).all() and np.isfinite(a.mag).all()
    y = a.eta.to_numpy() * 1000
    mag = a.mag.to_numpy()
    selected = []
    stats = []
    for source, i in a.groupby("source_id", sort=False).indices.items():
        if len(i) < 35:
            continue
        j = i
        for _ in range(2):
            ra = project(X[j], y[j])
            rg = mag[j] - mag[j].mean()
            cut = (np.abs(ra - np.median(ra)) <= 5 * max(mad(ra), 20)) & (
                np.abs(rg - np.median(rg)) <= 5 * max(mad(rg), 0.5)
            )
            j = j[cut]
            if len(j) < 35:
                break
        if len(j) < 35 or np.linalg.matrix_rank(X[j]) != 5:
            continue
        ra = project(X[j], y[j])
        rg = mag[j] - mag[j].mean()
        stats.append((source, len(j), mad(ra), mad(rg)))
        if not loose and (mad(ra) > 600 or mad(rg) > 8):
            continue
        selected.append(pd.DataFrame(dict(i=j, AL=ra, G=rg)))
    s = pd.DataFrame(stats, columns=["sid", "n", "ALmad", "Gmad"])
    print(
        field,
        "stars with 35+ visits",
        len(s),
        s.quantile([0.05, 0.25, 0.5, 0.75, 0.95, 0.99]).iloc[:, 1:],
    )
    z = pd.concat(selected).set_index("i")
    a = a.join(z, how="inner").sort_values("t").reset_index(drop=True)
    assert not a.duplicated(["source_id", "transit_id"]).any()
    # One passage per telescope sweep. Group nearby sweeps into observing episodes for resampling.
    a["passage"] = ((a.t.diff() > 120) | (a.fov.diff() != 0)).cumsum() - 1
    a["block"] = (a.t.diff() > 7 * 86400).cumsum()
    assert a.passage.min() == 0 and not a.duplicated(["source_id", "passage"]).any()
    rnd = np.random.default_rng(6549)
    codes = pd.factorize(a.source_id, sort=True)[0]
    a["fold"] = rnd.permutation(codes.max() + 1)[codes] % 5
    print(
        field,
        len(a),
        a.source_id.nunique(),
        "passes",
        a.passage.nunique(),
        "blocks",
        a.block.nunique(),
        "root MS",
        np.sqrt((a[["AL", "G"]] ** 2).mean()).to_dict(),
        "max lag",
        a.groupby("passage").t.agg(np.ptp).max(),
    )
    a.to_parquet(
        base / (field + ("_loose" if loose else "_sample") + ".parquet"), index=False
    )


if __name__ == "__main__":
    for field in ["LMC", "SMC"]:
        build(Path(sys.argv[1]), field, "--loose" in sys.argv)
