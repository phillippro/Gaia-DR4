"""Locate leverage in the wrong-phase reference; no clipping in the primary analysis."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation as mad

from difference import OUT, all_stamps

rows = []
for key, secs in all_stamps().items():
    for s in secs:
        a = s["a"]
        v = a.templates([0, 0])[0]
        M = s["W"] @ v
        norm = v @ M
        score = s["off"] @ M / norm
        z = score / mad(score, scale="normal")
        k = np.argmax(z)
        d = np.array(s["centers"]) + s["offsets"][k]
        ix, w, pr = s["packed"][k]
        info = {
            "target": key,
            "sector": a.s,
            "n": len(z),
            "max_z": z[k],
            "min_z": z.min(),
            "frac5": (z > 5).mean(),
            "n5": (z > 5).sum(),
            "max_skew_pha": s["offsets"][k],
            "tc": " ".join(f"{c:.6f}" for c in d),
            "ap_ppm": w @ a.flux[ix] * 1e6,
            "bg": w @ a.sky[ix],
            "xjump": w @ a.cx[ix],
            "yjump": w @ a.cy[ix],
            "l2max": np.max(np.linalg.norm(s["off"], axis=1)),
        }
        rows.append(info)
        print(info, flush=True)
pd.DataFrame(rows).to_csv(OUT / "null_sectors.csv", index=False, float_format="%.10g")
