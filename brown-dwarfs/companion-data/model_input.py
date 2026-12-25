"""Freeze only the observed part of two SVO BT-Settl CIFIST model spectra.

SVO lists air wavelengths. Here use the standard dry-air refractive index
in the form used by SDSS, with iteration on the vacuum wavelength.
"""
import json
from pathlib import Path

import numpy as np

from atmosphere import C
from inventory import save, sha


def vacuum(air_nm):
    v = air_nm
    for _ in range(3):
        s = (1000.0 / v) ** 2
        v = air_nm * (1.0 + 0.05792105 / (238.0185 - s) + 0.00167917 / (57.362 - s))
    return v


def main():
    out = {}
    desc = []
    for T in (1300, 2200):
        key = "model_" + str(T)
        query = json.loads(Path("queries/" + key + ".json").read_text())
        p = Path(query["path"])
        wa, f = np.loadtxt(p, unpack=True)
        for name, lo, hi, step in [("nir", 1175.0, 1325.0, 0.40), ("red", 620.0, 960.0, 2.0)]:
            if T == 1300 and name == "red":
                continue
            keep = (wa > 10.0 * (lo - 2.0)) & (wa < 10.0 * (hi + 2.0)) & np.isfinite(f)
            v = vacuum(wa[keep] / 10.0)
            w, idx = np.unique(v, return_index=True)
            x = np.arange(C * np.log(lo), C * np.log(hi), step)
            flux = np.interp(x, C * np.log(w), f[keep][idx])
            out[name + str(T)] = flux.astype("f4")
            out[name] = x
            desc.append(
                dict(
                    key=key,
                    temperature_K=T,
                    logg=5.0,
                    metallicity=0.0,
                    band=name,
                    start_nm=lo,
                    end_nm=hi,
                    delta_kms=step,
                    median_native_step_kms=np.median(np.diff(C * np.log(w))),
                    path=str(p),
                    url=query["url"],
                    sha256=sha(p),
                )
            )
    save("input/bt_models.csv", desc)
    np.savez_compressed("input/bt.npz", **out)


if __name__ == "__main__":
    main()
