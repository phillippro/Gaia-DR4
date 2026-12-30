"""Regenerate the AL+RV posterior before any prospective velocity is observed."""

import argparse
import sys
from pathlib import Path
from io import BytesIO
import zipfile
import numpy as np
import pandas as pd
from scipy.special import softmax


def make(path, output, base):
    sys.path.insert(0, str(base))
    import tic

    with zipfile.ZipFile(path) as z:

        def read(name):
            return BytesIO(z.read("TIC119830871/tic/" + name))

        a = pd.read_csv(read("data/ast_transit.csv"))
        v = pd.read_csv(read("data/rv.csv")).query("use==True")
        s = pd.read_csv(read("out/samples_robust.csv.gz"), compression="gzip")
        wins = [dict(np.load(read(f"out/pixel0_{sec}.npz"))) for sec in (16, 56, 83)]
    assert len(a) == 131 and len(v) == 56
    d, ess = tic.refit(a, v, s, np.random.default_rng(19571730))
    dot, norm, parts = tic.tess(d, wins)
    d["wt"] = softmax(dot - 0.5 * norm)
    d["wt_ex56"] = softmax(parts[0] + parts[2])
    d["wt_WD"] = softmax(
        dot * (1 - 0.004**2 / (2 * d.RE.values**2))
        - 0.5 * norm * (1 - 0.004**2 / (2 * d.RE.values**2)) ** 2
    )
    assert abs(d.wt @ (d.b < 1) - 0.230551) < 0.00001
    print("ESS, probability of crossing", ess, d.wt @ (d.b < 1))
    print(d.quantile([0.16, 0.50, 0.84]).T)
    d.to_csv(output, index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument(
        "--base", type=Path, default=Path(__file__).resolve().parents[2] / "tic"
    )
    p.add_argument("--out", type=Path, default=Path("draws.csv.gz"))
    a = p.parse_args()
    make(a.archive, a.out, a.base)
