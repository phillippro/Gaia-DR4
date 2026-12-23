"""Contiguous time and flux means at ~10-min cadence for replay; retain actual widths."""

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from orbit import base


def reduce_lc(d):
    arr = []
    for sec, q in d.groupby("sector"):
        f = q.flux.to_numpy()
        t = q.t.to_numpy()
        assert (np.diff(t) > 0).all()
        w = q.texp.iloc[0]
        size = max(1, round(600 / (86400 * w)))
        if len(q) < 20:
            continue
        starts = np.r_[0, np.where(np.diff(t) > w * 1.4)[0] + 1, len(t)]
        ix = np.concatenate(
            [np.arange(a, b, size) for a, b in itertools.pairwise(starts)]
        )
        n = np.diff(np.r_[ix, len(t)])
        md = q.dilution.iloc[0]
        if not np.isfinite(md):
            md = 1.0
        # Each bin consists of contiguous cadences, with no interpolation across gaps.
        arr.append(
            np.array(
                [
                    np.add.reduceat(t, ix) / n,
                    np.add.reduceat((f - 1) * 1e6, ix) / n,
                    n * w,
                    np.full(len(n), sec),
                    np.full(len(n), md),
                    n,
                ]
            ).T
        )
    return np.vstack(arr)


def convert(path, dst):
    out = dst / (path.stem.split(".")[0] + ".npz")
    d = pd.read_csv(path)
    f = reduce_lc(d)
    np.savez_compressed(
        out,
        t=f[:, 0],
        y=f[:, 1].astype("f4"),
        w=f[:, 2].astype("f4"),
        sec=f[:, 3].astype("i2"),
        dil=f[:, 4].astype("f4"),
        n=f[:, 5].astype("i2"),
    )


if __name__ == "__main__":
    import multiprocessing as mp

    src = Path(sys.argv[1])
    dst = base / "tess"
    dst.mkdir(exist_ok=True)
    with mp.Pool(4) as p:
        p.starmap(
            convert,
            [
                (f, dst)
                for f in src.glob("*.csv.gz")
                if ".tmp" not in f.name
                and (
                    not (dst / (f.stem.split(".")[0] + ".npz")).exists()
                    or f.stat().st_mtime
                    > (dst / (f.stem.split(".")[0] + ".npz")).stat().st_mtime
                )
            ],
        )
