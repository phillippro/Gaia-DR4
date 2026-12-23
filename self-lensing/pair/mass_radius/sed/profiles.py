"""Fixed-mass atmosphere sensitivity test. Run this file from the sed folder or by relative path."""

import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sed
from sed import make_grid as grid


def prepare_he(raw):
    grid.setup(raw)
    return grid.dwarf("helium")[0]


def profile(raw):
    # This is run as a separate script; avoid changing the sampler atmosphere grid.
    systems = {"H": sed.DA, "He": prepare_he(raw)}
    eth = 6371 / 695700
    cholesky = np.linalg.cholesky(sed.cov)
    depth = 3613.0
    depth_err = np.hypot(234.0, 0.05 * depth)
    output = []
    for atm, surface in systems.items():
        sed.DA = surface
        for omit in ("NUV", "FUV", "TESS", "none"):

            def fit(x, values=False):
                t, r, tw, rw, ebv = x
                a, b = sed.evaluate(
                    t, r, tw, rw * eth, 1.07, ebv, 138.16, feh=-0.081, return_flux=True
                )
                vec = a + b
                eclipse = 1.0e6 * b[-2] / vec[-2]
                z = np.r_[
                    np.linalg.solve(cholesky, vec[:-2] - sed.obs),
                    (eclipse - depth) / depth_err,
                ]
                if values:
                    return vec, z, eclipse
                return np.r_[
                    z[:14],
                    z[14:][np.array(["FUV", "NUV", "TESS"]) != omit],
                    (t - 4403) / 130,
                ]

            bounds = ([4000, 0.49, 6500, 0.42, 0.0], [5100, 0.84, 29000.0, 3.0, 0.054])
            starts = [
                [4300, 0.65, 11500, 0.94, 0.035],
                [4250, 0.65, 9800, 1.9, 0.005],
                [4350, 0.63, 16000, 0.71, 0.05],
            ]
            result = min(
                (least_squares(fit, x, bounds=bounds) for x in starts),
                key=lambda x: x.cost,
            )
            t, r, tw, rw, ebv = result.x
            g2 = np.log10(sed.G0 * 1.07 / (rw * eth) ** 2)
            assert 7.45 < g2 < 9.30 and result.success
            vec, z, eclipse = fit(result.x, True)
            # WidthEff and WavelengthPivot in angstrom from the GALEX.NUV SVO response.
            band_hz = 2.99792458e18 * 768.31417796742 / 2300.7848229251**2
            Lmiss = (
                4
                * np.pi
                * (138.16 * grid.PC * 100) ** 2
                * band_hz
                * (sed.obs[-1] - vec[-3])
                * 1.0e-29
            )
            L1 = 4 * np.pi * (r * grid.RS) ** 2 * 5.670374419e-8 * t**4 * 1.0e7
            output.append(
                dict(
                    atmosphere=atm,
                    omitted=omit,
                    T1=t,
                    R1_solar=r,
                    T2=tw,
                    R2_earth=rw,
                    E_BV=ebv,
                    logg2=g2,
                    FUV_uJy=vec[-4],
                    NUV_uJy=vec[-3],
                    eclipse_ppm=eclipse,
                    NUV_missing_uJy=sed.obs[-1] - vec[-3],
                    approx_apparent_NUV_excess_erg_s=Lmiss,
                    approx_apparent_NUV_excess_over_L1=Lmiss / L1,
                    chi2=np.sum(result.fun**2),
                    chi2_optIR=np.sum(z[:14] ** 2),
                )
            )
    sed.DA = systems["H"]
    return pd.DataFrame(output)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=grid.UV / "raw")
    ap.add_argument("--output", type=Path, default=grid.HERE / "profiles.csv")
    args = ap.parse_args()
    results = profile(args.raw)
    results.to_csv(args.output, index=False)
    print(results.round(4).to_string(index=False))
