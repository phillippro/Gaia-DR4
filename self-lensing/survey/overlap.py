"""Epoch-by-epoch overlap of Gaia AF and unbinned TESS for TIC 52869343."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from followup import B
from orbit import base

if __name__ == "__main__":
    af = pd.read_csv(base / "results/fixed_af.csv")
    d = pd.read_csv(Path(sys.argv[1]) / "ap5.csv.gz")
    out = []
    for g in af[af.source_id == B].itertuples():
        c = 3679.654413 + 16.618589 * g.cycle
        for sec, q in d.groupby("sector"):
            t = q.t.values
            f = q.flux.values
            u = (t - c) * 24 / 3.35
            j = np.argmin(abs(t - g.btjd))
            if abs(t[j] - g.btjd) > 0.5 * q.texp.iloc[j]:
                continue
            off = (abs(u) <= 1.8) & (abs(u) > 0.65)
            assert off.sum() > 6
            r = (f - np.polyval(np.polyfit(u[off], f[off], 1), u)) * 1e6
            for k in np.where(abs(u) < 0.5)[0]:
                out.append(
                    [
                        g.transit_id,
                        g.btjd,
                        sec,
                        t[k],
                        (t[k] - g.btjd) * 1440,
                        q.texp.iloc[k] * 1440,
                        k == j,
                        r[k],
                        np.std(r[off], ddof=2),
                        g.local_ppm,
                        g.local_err,
                    ]
                )
    pd.DataFrame(
        out,
        columns=[
            "transit_id",
            "gaia_btjd",
            "sector",
            "tess_btjd",
            "delta_min",
            "width_min",
            "simultaneous",
            "tess_ppm",
            "flank_rms_ppm",
            "gaia_local_ppm",
            "gaia_local_err",
        ],
    ).to_csv(base / "results/overlap.csv", index=False)
