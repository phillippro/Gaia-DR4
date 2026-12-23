"""Build atmosphere surface-flux tables for TIC 63082902. Fluxes in µJy at 10pc for 1 R_sun."""

import argparse
from pathlib import Path
import re
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from scipy.interpolate import PchipInterpolator
from extinction import ccm89

HERE = Path(__file__).resolve().parent
UV = HERE.parents[1] / "uv3"
C = 2.99792458e17  # nm/s
RS = 6.957e8
GM = 1.3271244e20
PC = 3.08567758149e16
G0 = GM * 100 / RS**2
xp_edges = [425, 475, 525, 575, 625, 700, 775, 850, 925, 1000]
ir = ["2MASS.J", "2MASS.H", "2MASS.Ks", "WISE.W1", "WISE.W2"]
other = ["GALEX.FUV", "GALEX.NUV", "TESS.Red", "GAIA3.G"]
names = [f"XP{a}-{b}" for a, b in zip(xp_edges, xp_edges[1:])] + ir + other
Emax = 0.060


def atten(w, e):
    av = ccm89(np.clip(w * 10, 1000.0, 33000.0), 3.1 * e, 3.1)
    av[w > 3300] *= (w[w > 3300] / 3300) ** -1.61
    return 10 ** (-0.4 * av)


def response(file):
    w, y = Table.read(file, format="votable").to_pandas().to_numpy().T

    def param(name):
        return float(
            re.search('name="' + name + '" value="([^"]+)"', file.read_text()).group(1)
        )

    w = w * 0.1
    # weight in wavelength space for comparison of f_nu
    v = y * w ** (param("DetectorType") - 2)
    return w, v / np.trapezoid(v, w), param("ZeroPoint")


def average(f):
    return np.stack([f[..., i].mean(axis=-1) for i in masks], axis=-1)


def measured(here):
    xp = pd.read_csv(UV / "63082902_xp.csv")
    wx, f, err = xp.to_numpy().T
    z = f * wx**2 / C * 1e32
    noise = err * wx**2 / C * 1e32
    xp = average(z)
    # Each bin carries a conservative model floor as well as the mean formal error.
    sx = np.hypot(average(noise), 0.035 * xp)
    phot = []
    for cat, columns in [
        ("mass", ["Jmag", "Hmag", "Kmag"]),
        ("wise", ["W1mag", "W2mag"]),
    ]:
        row = pd.read_csv(
            raw / f"63082902_{cat}.tsv", sep="\t", comment="#", dtype=str
        ).iloc[2]
        for col in columns:
            phot.append([float(row[col]), float(row["e_" + col])])
    mag, sig = np.array(phot).T
    fir = 1e6 * np.array([bands[b][2] for b in ir]) * 10 ** (-0.4 * mag)
    si = fir * np.hypot(0.04, 0.4 * np.log(10) * sig)
    rows = pd.read_csv(UV / "63082902_galex_match.csv")
    good = rows[
        (rows.sep_arcsec < 2)
        & (rows.fuv_artifact == 0)
        & (rows.nuv_artifact == 0)
        & (rows.fuv_mag > 0)
    ]
    uv = good.loc[good.exptime_s.idxmax()]
    fuv, nuv = uv.fuv_flux, uv.nuv_flux
    obs = np.r_[xp, fir, fuv, nuv]
    s = np.r_[
        sx,
        si,
        np.hypot(uv.fuv_fluxerr, 0.15 * fuv),
        np.hypot(uv.nuv_fluxerr, 0.075 * nuv),
    ]
    # XP calibration and IR zero point errors shared across measurements.
    cov = np.diag(s**2)
    cov[:-2, :-2] += 0.025**2 * np.outer(obs[:-2], obs[:-2])
    cov[: len(xp), : len(xp)] += 0.025**2 * np.outer(xp, xp)
    pd.DataFrame(
        dict(
            band=names[:-2],
            uJy=obs,
            diag_sigma_uJy=s,
            full_sigma_uJy=np.sqrt(np.diag(cov)),
        )
    ).to_csv(here / "photometry.csv", index=False)
    return obs, cov


def star():
    values = []
    for t in np.arange(3500, 6251, 250):
        metals = []
        for met in ["ckm05", "ckp00", "ckp02"]:
            file = (raw if t >= 4000 else HERE / "raw") / f"{met}_{t}.fits"
            d = fits.getdata(file)
            w = d["WAVELENGTH"].astype(float) * 0.1
            gravities = []
            for k in [35, 40, 45, 50]:
                f = d[f"g{k}"].astype(float) * 0.01 * (RS / PC / 10) ** 2 * 1e32
                data = []
                for ebv in [0.0, Emax]:
                    ff = f * atten(w, ebv)
                    xp = average(np.interp(wx, w, ff) * wx**2 / C)
                    phot = []
                    for b in ir + other:
                        x, y, _ = bands[b]
                        phot.append(np.trapezoid(np.interp(x, w, ff) * x**2 / C * y, x))
                    data.append(np.r_[xp, phot])
                gravities.append(data)
            metals.append(gravities)
        values.append(metals)
    v = np.array(values)
    assert np.min(v[..., :-4]) > 0
    return np.log(np.maximum(1e-22, v))


def dwarf(atm):
    grids = []
    for file in sorted(raw.glob("Table_Mass_*")):
        lines = file.read_text().splitlines()
        i = next((j for j, s in enumerate(lines) if atm in s), None)
        if i is None:
            continue
        d = np.array(
            [s.split() for s in lines[i + 2 : i + 2 + int(lines[i].split()[0])]], float
        )
        d = d[
            (d[:, 0] >= 4000)
            & (d[:, 0] <= 40000)
            & np.isfinite(d[:, 40:42]).all(axis=1)
        ]
        mass = float(file.name.split("_")[-1])
        # Divide out the tabulated emitting area to infer surface intensities at g and T.
        r2 = G0 * mass / 10 ** d[:, 1]
        g = d[:, 1]
        lam = np.array([355.0, 481.0, 617.0, 752.0, 866.0, 962.0, 1235.0])
        fnu = 3631e6 * 10 ** (-0.4 * d[:, [24, 29, 30, 31, 32, 33, 9]])
        fnu[:, -1] *= 1594 / 3631
        fp = PchipInterpolator(np.log(lam), np.log(fnu), axis=-1)
        fg = bands["GAIA3.G"][2] * 1e6 * 10 ** (-0.4 * d[:, 37])
        fir = (
            1e6
            * np.array([bands[b][2] for b in ir])
            * 10 ** (-0.4 * d[:, [9, 10, 11, 16, 17]])
        )
        uv = 3631e6 * 10 ** (-0.4 * d[:, 40:42])
        entries = []
        for e in [0.0, Emax]:
            xp = average(np.exp(fp(np.log(wx))) * atten(wx, e))
            wd_ir = fir * atten(np.array([1235.0, 1662.0, 2159.0, 3353.0, 4603.0]), e)
            wd_uv = uv * 10 ** (-0.4 * e * np.array([8.06, 7.95]))
            w, p, _ = bands["TESS.Red"]
            tess = np.trapezoid(np.exp(fp(np.log(w))) * p * atten(w, e), w, axis=-1)
            w, p, _ = bands["GAIA3.G"]
            gw = np.exp(fp(np.log(w))) * p
            gg = (
                fg
                * np.trapezoid(gw * atten(w, e), w, axis=-1)
                / np.trapezoid(gw, w, axis=-1)
            )
            entries.append(np.c_[xp, wd_ir, wd_uv, tess, gg] / r2[:, None])
        curves = np.c_[g, np.log(np.hstack(entries))]
        grids.append(
            PchipInterpolator(d[:, 0], curves, axis=0)(np.arange(6000, 30001, 100))
        )
    mat = np.array(grids)
    gg = np.arange(147, 189) * 0.05
    series = []
    for vals in mat.transpose(1, 0, 2):
        assert np.all(np.diff(vals[:, 0]) > 0)
        series.append(
            np.array([np.interp(gg, vals[:, 0], col) for col in vals[:, 1:].T]).T
        )
    return np.array(series).reshape(len(series), len(gg), 2, len(names)), mat[
        [0, -1], :, 0
    ]


def setup(source):
    global raw, bands, wx, masks
    raw = source
    bands = {
        b: response((HERE / "raw" if b == "GAIA3.G" else raw) / (b + ".xml"))
        for b in ir + other
    }
    wx = pd.read_csv(UV / "63082902_xp.csv").to_numpy()[:, 0]
    masks = [(wx >= a) & (wx < b) for a, b in zip(xp_edges, xp_edges[1:])]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, default=UV / "raw")
    p.add_argument("--output", type=Path, default=HERE / "surface.npz")
    args = p.parse_args()
    setup(args.raw)
    here = args.output.resolve().parent
    obs, cov = measured(here)
    primary = star()
    WD, gl = dwarf("hydrogen")
    print("observations", obs, "primary", primary.shape, "DA", WD.shape)
    np.savez_compressed(
        args.output,
        obs=obs,
        cov=cov,
        primary=primary,
        DA=WD,
        g_limits=gl,
        bands=names,
        G0=G0,
    )
