"""Wavelength zero point control and extraction of H-band source pixels."""
from pathlib import Path

import numpy as np
import pandas as pd

from atmosphere import Sky, fit_tau, pixels
from crires_input import EXTRACT, full
from inventory import save

HOT = ["leo", "ori", "beta"]
NAMES = ["shift", "slope", "curve", "dry", "scale_water", "width"]


def load():
    d = pd.read_csv("input/crires_headers.csv")
    a = np.load(EXTRACT)
    return d, np.array([a[k] for k in ["wave", "flux", "err", "mask"]]).transpose(1, 2, 0, 3)


def run():
    sky = Sky()
    meta, science = load()
    sources = [(m, full("raw/hband_" + m + ".fits")[0][:, :4, :], 1.1) for m in HOT]
    n, z, _, q = science.shape
    sources += [(r.date, science[i], r.airmass) for i, r in meta.iterrows()]
    rows = []
    out = np.zeros((len(sources), z, 6, q), float)
    for ind, (obj, data, air) in enumerate(sources):
        for h, (w, y, e, mask) in enumerate(data):
            rec = dict(tag=obj, order=h // 3 + 2, det=h % 3 + 1, h=h, source=ind - len(HOT))
            raw = pixels(y, e, mask)
            if raw is None:
                continue
            b, s, valid, sn = raw
            fit = fit_tau(w, b, s, valid, sky, air=air, inflate=0.068 if ind >= 3 else 0.02)
            if fit is None:
                continue
            params, se, lam, trans, dv, rms = fit
            good = valid & (trans > 0.90) & (abs(dv) < 0.05)
            out[ind, h] = np.array([lam, b, s, valid, trans, dv])
            rows.append(
                dict(
                    **rec,
                    **dict(zip(NAMES, params)),
                    **dict(zip([k + "_se" for k in NAMES], se)),
                    snr=sn,
                    good=good.sum(),
                    deep=((trans < 0.8) & valid).sum(),
                    resid=rms
                )
            )
            if np.any(~np.isfinite(params)):
                raise ValueError("Invalid calibration")
        if (ind + 1) % 4 == 0:
            print(ind, obj, flush=True)
    Path("scratch").mkdir(exist_ok=True)
    np.save("scratch/calibrated.npy", out)
    save("results/crires_telluric.csv", rows)
    d = pd.DataFrame(rows)
    print(
        d[d.source >= 0]
        .groupby(["h"])[
            ["shift", "shift_se", "dry", "scale_water", "width", "snr", "good", "deep", "resid"]
        ]
        .median()
        .round(3)
        .to_string()
    )


if __name__ == "__main__":
    run()
