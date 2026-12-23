"""Project joint posterior rows into two HST apertures. Planning approximation."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from scipy.interpolate import RegularGridInterpolator
from extinction import ccm89

here = Path(__file__).resolve().parent
root = here.parents[1]
sys.path.insert(0, str(root))
import sed
import argparse

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--uv", type=Path, default=root.parent / "uv3/raw")
args = p.parse_args()
w = np.arange(1300.0, 11000.1, 3.0)


def comp(name, col=1):
    f = fits.getdata(here / "raw" / (name + "_syn.fits"))
    return np.interp(w, f.field(0), f.field(col), left=0, right=0)


def response(name):
    if name.startswith("GALEX"):
        path = args.uv / (name + ".xml")
    else:
        path = here / "raw" / (name + ".xml")
    q = Table.read(path, format="votable").to_pandas().to_numpy()
    return np.interp(w, q[:, 0], q[:, 1], left=0, right=0)


def kernel(name):
    if name == "F150LP":
        file = "ACS_SBC.F150LP"
        components = "acs_f150lp_007 acs_hrc_m12_006 acs_sbc_mama_013 hst_ota_007 acs_f150lp_tds_def_010"
        ee = comp("acs_sbc_aper_004", "APER#0.3")
    else:
        file = "WFC3_UVIS2.F225W"
        components = "wfc3_uvis_f225w_004 wfc3_uvis_ccd2_003 wfc3_uvis_cor_003 wfc3_pom_001 wfc3_uvis_mir1_002 wfc3_uvis_mir2_002 wfc3_uvis_iwin_002 wfc3_uvis_owin_002 wfc3_uvis_f225wf2_003 hst_ota_007"
        ee = comp("wfc3_uvis_aper_002", "APER#0.15")
        ee[w < 2000] = 0.717
        ee[w > 8000] = 0.80
    t = np.prod([comp(k) for k in components.split()], axis=0)
    s = response(file)
    ratio = np.sum(s / w) / np.sum(t / w)
    assert abs(ratio - 1) < 0.05
    t = np.where((w < np.max(w[s > 0])) & (w >= np.min(w[s > 0])), s, t * ratio)
    r = t * 45238.93416 / 6.62607015e-27 * 1e-29 * 3 / w
    return np.array([r, r * ee, r * ee * (w > 3000), r * ee * (w > 4000)])


bands = ("F150LP", "F225W")
K = np.vstack([kernel(i) for i in bands])


def primary():
    d = np.empty((4, 3, 3, K.shape[0]))
    for i, t in enumerate([4000, 4250, 4500, 4750]):
        st = []
        for met in ["ckm05", "ckp00"]:
            f = fits.getdata(args.uv / f"{met}_{t}.fits")
            fg = (
                np.array(
                    [np.interp(w, f["WAVELENGTH"], f[f"g{g}"]) for g in [40, 45, 50]]
                )
                * 1e8
                * (6.957e10 / 3.08567758149e19) ** 2
                * 1e29
                * w**2
                / 2.99792458e18
                / 1e8
            )
            st.append(fg)
        mixed = 0.162 * st[0] + 0.838 * st[1]
        for j, ebv in enumerate([0, 0.03, 0.06]):
            ext = 10 ** (-0.4 * ccm89(w, 3.1 * ebv, 3.1))
            d[i, :, j, :] = (mixed * ext) @ K.T
    return RegularGridInterpolator(
        ([4000, 4250, 4500, 4750], [4, 4.5, 5], [0, 0.03, 0.06]), np.log(d)
    )


def extra():
    f = response("GALEX.FUV") / w
    g = response("GALEX.NUV") / w
    return np.vstack((f / f.sum(), g / g.sum()))


G = extra()


def template(fuv, nuv, T=None, slope=0, bound=1800.0):
    # Nonnegative FUV and NUV continua normalized separately with GALEX band weights.
    # UV excess cuts off at 3000 A. DA continuum is extrapolated longward.
    if T is None:
        src = (w / 2000.0) ** slope * (w < 3000)
    else:
        src = (2000.0 / w) ** 3 / np.expm1(1.4387769e8 / (T[:, None] * w))
    src = np.atleast_2d(src)
    a = src * (w < bound)
    b = src * (w >= bound)
    a = a / (a @ G[0])[:, None]
    b = b / (b @ G[1])[:, None]
    n = np.maximum(0, nuv - (a @ G[1]) * fuv)
    return fuv[:, None] * (a @ K.T) + n[:, None] * (b @ K.T)


def summarize(tag, f):
    p = f[["T1", "R1", "T2", "R2", "M2", "EBV", "plx", "M1"]].to_numpy()
    t, r, t2, r2, m2, e, plx, m1 = p.T
    _, wd = sed.evaluate(
        t, r, t2, r2, m2, e, 1000 / plx, feh=-0.081, m1=m1, return_flux=True
    )
    k = (
        np.exp(Kstar(np.c_[t, np.log10(sed.G0 * m1 / r**2), e]))
        * (r * plx * 0.01)[:, None] ** 2
    )
    dwarf = np.vstack(
        [
            template(wd[ii, -4], wd[ii, -3], t2[ii])
            for ii in np.array_split(np.arange(len(t)), 32)
        ]
    )
    x = template(f.exFUV.to_numpy(), f.exNUV.to_numpy())
    result = {"index": np.arange(len(t))}
    for n, band in enumerate(bands):
        i = n * 4
        tot = k + dwarf + x
        result[band + "_global"] = tot[:, i]
        result[band + "_total"] = tot[:, i + 1]
        result[band + "_WD"] = dwarf[:, i + 1]
        result[band + "_primary"] = k[:, i + 1]
        result[band + "_extra"] = x[:, i + 1]
        result[band + "_depth"] = dwarf[:, i + 1] / tot[:, i + 1]
        result[band + "_red3"] = tot[:, i + 2] / tot[:, i + 1]
        result[band + "_red4"] = tot[:, i + 3] / tot[:, i + 1]
        for s in (-3, 3):
            alt = template(f.exFUV.to_numpy(), f.exNUV.to_numpy(), slope=s)
            result[band + f"_depth_s{s}"] = (
                dwarf[:, i + 1] / (dwarf + k + alt)[:, i + 1]
            )
    if tag.startswith("fixed"):
        for br in [1750.0, 1800.0, 1850.0, 1900.0, 2000.0]:
            ex = template(f.exFUV.to_numpy(), f.exNUV.to_numpy(), bound=br)
            # shifting the break changes which part of the two-band interpolation is red.
            for n, band in enumerate(bands):
                i = 4 * n + 1
                rate = dwarf[:, i] + k[:, i] + ex[:, i]
                fraction = dwarf[:, i] / rate
                sensitivity.append(
                    [
                        tag,
                        band,
                        br,
                        np.median(rate),
                        np.median(ex[:, i]),
                        *np.quantile(fraction, [0.16, 0.5, 0.84]),
                    ]
                )
    d = pd.DataFrame(result)
    d.to_csv(
        here / (tag + ".csv.gz"),
        index=False,
        float_format="%.10g",
        compression={"method": "gzip", "mtime": 0},
    )
    print(tag, d.median().round(5).to_dict(), flush=True)
    q = d.drop(columns=["index"]).quantile([0.16, 0.5, 0.84]).T
    q.columns = ["p16", "p50", "p84"]
    q["model"] = tag
    return q


if __name__ == "__main__":
    Kstar = primary()
    frames = []
    sensitivity = []
    for tag in ("native", "inflated", "uvfree"):
        f = pd.read_csv(root / "results" / (tag + ".csv.gz"))
        frames.append(summarize(tag, f))
        if tag != "uvfree":
            g = f.copy()
            g["R2"] = (0.91 if tag == "native" else 1.54) * 6371.0 / 695700.0
            frames.append(summarize("fixed_" + tag, g))
    pd.DataFrame(
        sensitivity,
        columns=[
            "model",
            "band",
            "break_A",
            "rate",
            "extra",
            "depth16",
            "depth50",
            "depth84",
        ],
    ).to_csv(here / "sensitivity.csv", index=False, float_format="%.9g")
    pd.concat(frames).to_csv(here / "rates.csv", index_label="quantity")
