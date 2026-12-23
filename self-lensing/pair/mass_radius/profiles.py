"""Plots and independent integration checks from posterior draws. No refitting."""

import os, tempfile, subprocess
import ctypes as C
import pandas as pd, numpy as np
from joint import System, here, out, evaluate_orbit, names
from transit import extract
import sed


def curve(d):
    a = np.ascontiguousarray(
        d[
            [
                "b",
                "b_occ",
                "tau",
                "tau_occ",
                "RE_R1",
                "R2",
                "R1",
                "u",
                "v",
                "depth_occ",
                "contrast",
                "P",
            ]
        ].to_numpy()
    )
    hours = np.linspace(-3.5, 3.5, 421)
    y = np.zeros((len(d), len(hours), 2))
    with tempfile.TemporaryDirectory() as temp:
        lib = temp + "/profiles.so"
        subprocess.run(
            [
                os.getenv("CXX", "g++"),
                "-O3",
                "-std=c++17",
                "-shared",
                "-fPIC",
                str(here / "profiles.cpp"),
                "-o",
                lib,
            ],
            check=True,
        )
        ob = C.CDLL(lib)
        assert ob.load_lens(os.fsencode(here / "lens/grid.bin")) == 1
        fn = ob.profiles
        fn.argtypes = [C.c_int, C.c_void_p, C.c_int, C.c_void_p, C.c_void_p]
        fn.restype = None
        fn(len(d), a.ctypes.data, len(hours), hours.ctypes.data, y.ctypes.data)
    q = np.quantile(y, [0.16, 0.5, 0.84], axis=0)
    data = pd.DataFrame(dict(hour=hours))
    for j in [0, 1]:
        for p, label in enumerate([16, 50, 84]):
            data[f"y{j}_{label}"] = q[p, :, j]
    data.to_csv(out / "curves.csv", index=False, float_format="%.8g")
    # Linear offsets for display from sidebands only. Empirical uncertainties across events.
    rows = []
    for win in extract("A")[0]:
        s = win["side"]
        center = (d.occ if s else d.tc) + win["cycle"] * d.P
        x = 24 * (win["t"] + win["center"] - np.median(center))
        mask = abs(x) > 1.8
        y = (win["y"] - np.polyval(np.polyfit(x[mask], win["y"][mask], 1), x)) / win[
            "dil"
        ]
        for h in np.arange(-3.25, 3.5, 0.5):
            use = (x >= h - 0.25) & (x < h + 0.25)
            if use.any():
                rows.append([s, h, y[use].mean()])
    tab = pd.DataFrame(rows, columns=["side", "hour", "flux"])
    tab.groupby(["side", "hour"]).flux.agg(["mean", "sem", "count"]).to_csv(
        out / "folded.csv"
    )


def channels(d):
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
        return_flux=True,
    )
    extra = np.zeros_like(a)
    extra[:, -4] = d.exFUV
    extra[:, -3] = d.exNUV
    z = a + b + extra
    tab = pd.read_csv(here / "sed/photometry.csv")
    for lab, x in [("K", a), ("DA", b), ("extra", extra), ("model", z)]:
        for k, val in zip(
            [16, 50, 84], np.quantile(x[:, :-2], [0.16, 0.5, 0.84], axis=0)
        ):
            tab[f"{lab}{k}"] = val
    tab["resid_sigma"] = (tab.uJy - tab.model50) / tab.full_sigma_uJy
    tab.to_csv(out / "sed_fit.csv", index=False, float_format="%.9g")


def validate(d):
    j = System("joint")
    x = np.ascontiguousarray(
        d[names[:12] + ["beta_G", "u", "v", "depth_occ", "plx", "contrast"]].to_numpy()
    )
    x[:, 15] *= 1e-6
    b = evaluate_orbit(j.dyn, x, 0)
    c = evaluate_orbit(j.dyn, x, 51)
    assert np.max(abs(b[:, 7] - d.M2)) < 1e-8
    assert np.max(abs(b[:, 15] - d.peak_phys)) < 0.01
    fm = d.P * 86400 * d.K**3 * (1 - d.e**2) ** 1.5 / (2 * np.pi * 1.32712440018e11)
    ratio = d.M2**3 * (1 - d.abs_cos**2) ** 1.5 / (d.M2 + d.M1) ** 2
    assert abs(fm / ratio - 1).max() < 2.0e-6

    def score(val):
        D, H, E, F = val[:, 21:25].T
        return np.array(
            [
                D - 0.5 * H,
                E * d.depth_occ - 0.5 * F * d.depth_occ**2,
                D / H * val[:, 15],
                E / F,
            ]
        )

    delta = abs(score(b) - score(c))
    tab = pd.DataFrame(
        dict(
            metric=["lnL_front", "lnL_back", "fitted_peak_ppm", "fitted_depth_ppm"],
            median=np.median(delta, axis=1),
            p95=np.quantile(delta, 0.95, axis=1),
            max=delta.max(axis=1),
        )
    )
    print(tab)
    tab.to_csv(out / "integration.csv", index=False)


if __name__ == "__main__":
    d = pd.read_csv(out / "native.csv.gz")
    channels(d)
    validate(d.iloc[::8])
    curve(d.iloc[::4])
