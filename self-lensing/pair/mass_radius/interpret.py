"""Radiative tests, conditional on complete secondary occultation and unobscured excess."""

import numpy as np, pandas as pd
from joint import out, EARTH
import sed
from scipy.special import logsumexp


def run():
    rows = []
    for name in [
        "native",
        "forecast",
        "uvfree",
        "inflated",
        "strict",
        "spot",
        "noUV",
        "weak",
    ]:
        d = pd.read_csv(out / (name + ".csv.gz"))
        a, b = sed.evaluate(
            d.T1,
            d.R1,
            d.T2,
            d.R2,
            d.M2,
            d.EBV,
            1000 / d.plx,
            feh=-0.081,
            m1=d.M1,
            spot_area=d.area,
            return_flux=True,
        )
        F = a + b
        F[:, -4] += d.exFUV.to_numpy()
        F[:, -3] += d.exNUV.to_numpy()
        depth = b / F
        diff = np.abs(d.NUV - d.exNUV - 200.5443)
        # Counterfactuals hold the track fixed (no orbital refit).
        mu = 1 - np.sqrt(1 - d.b**2)
        LD = (1 - d.u * mu - d.v * mu**2) / (1 - d.u / 3.0 - d.v / 6.0)
        alt = (
            (1 - d.depth_occ / 1e6)
            * 1e6
            * LD
            * (2 * d.RE_R1**2 - (1.54 * EARTH / d.R1) ** 2)
        )
        # Optical area needed to hide an extra fraction of light assuming a fixed shape.
        required = 1 - d.peak_phys / d.peak_fit
        q = 700**2 / np.maximum(1, d.peak_phys**2)
        extra = d.peak_phys * (d.D - d.H) * q / (1 + d.H * q)
        extra_sd = np.abs(d.peak_phys) * np.sqrt(q / (1 + d.H * q))
        rng = np.random.default_rng(1729)
        from scipy.special import ndtr

        # Absolute magnitude of distortion to fit when the matter radius changes and the light is unchanged.
        for key, val in dict(
            FUV_drop=depth[:, -4],
            NUV_drop=depth[:, -3],
            WD_FUV=b[:, -4],
            WD_NUV=b[:, -3],
            K_NUV=a[:, -3],
            NUV_deficit=diff,
            opaque154=alt,
            obstruction154=d.peak_small - alt,
            covered_fraction=required,
            logg1=np.log10(sed.G0 * d.M1 / d.R1**2),
            geometric_scale=d.peak_fit / d.peak_phys,
            upper_stellar_fraction=1 - d.peak_transparent / d.peak_fit,
            loggWD=np.log10(sed.G0 * d.M2 / d.R2**2),
        ).items():
            rows.append([name, key, *np.quantile(val, [0.025, 0.16, 0.5, 0.84, 0.975])])
        if name == "forecast":
            gain = d.D - 0.5 * d.H
            altgain = (
                gain
                + 0.5 * q * (d.D - d.H) ** 2 / (1 + d.H * q)
                - 0.5 * np.log1p(d.H * q)
            )
            print(
                "forecast",
                np.mean(ndtr(-d.resid_z)),
                logsumexp(altgain) - logsumexp(gain),
            )
            w = np.exp(altgain - logsumexp(altgain))
            extra_draw = rng.normal(extra, extra_sd)
            idx = np.argsort(extra_draw)
            rows.append(
                [
                    "flex",
                    "excess_peak",
                    *np.interp(
                        [0.025, 0.16, 0.5, 0.84, 0.975],
                        np.cumsum(w[idx]),
                        extra_draw[idx],
                    ),
                ]
            )
    data = pd.DataFrame(
        rows, columns=["model", "quantity", "p025", "p16", "p50", "p84", "p975"]
    )
    data.to_csv(out / "interpretation.csv", index=False, float_format="%.10g")
    print(
        data[
            (data.model.isin(["native", "inflated", "uvfree"]))
            & data.quantity.isin(
                ["FUV_drop", "NUV_drop", "obstruction154", "covered_fraction"]
            )
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
