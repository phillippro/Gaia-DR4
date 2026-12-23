"""Calibrate the previous TIC 63082902 image contrast against the same on-sky windows."""

from pathlib import Path
import sys
import argparse
import os, subprocess, tempfile
import ctypes as ct
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation as mad

here = Path(__file__).resolve().parent
pair = here.parent.parent
sys.path.insert(0, str(pair / "pix3"))
import pixels
from difference import event, train, prepare


def stamps(raw):
    pixels.CACHE = raw
    expected = pd.read_csv(pair / "pix3/pixel_manifest.csv")
    objects = []
    for row in expected.query("target=='A'").itertuples():
        a = pixels.Stamp("A", row.sector)
        assert row.sha256_t_and_pixels == a.man["sha256_t_and_pixels"]
        a.fit_prf()
        objects.append(a)
    return objects


def geometry(a, data, drop):
    good = np.array(data["centers"])
    if drop and a.s == 72:
        good = good[good > 3270]

    def stack(days):
        return train(a, [event(a, c + days)[0] for c in good])[:2]

    ids, w = stack(0.0)
    target = a.templates([0.0, 0.0])[0]
    m = target @ data["W"]
    null = []
    for delta in data["offsets"]:
        idx, ww = stack(delta)
        null.append(ww @ a.f[idx] @ m)
    scale = mad(np.asarray(null) / np.sqrt(m @ target), scale="normal") ** 2
    m /= scale
    return (
        (w @ a.f[ids]) @ m,
        m @ target,
        a.t[ids],
        a.texp,
        w * (m @ target),
        np.asarray(null) / scale,
    )


def primitive(z):
    return 0.5 * (z * np.sqrt(np.maximum(0.0, 1.0 - z * z)) + np.arcsin(z))


def projection(t, texp, w, d):
    P, t0, D, b, u = (d[x].to_numpy()[:, None] for x in ["P", "tc", "D_h", "b", "u"])
    dt = t[None, :] - t0
    dt -= P * np.rint(dt / P)
    mu = np.sqrt(np.maximum(0.0, 1.0 - b * b))
    hw = D / 48
    lo = np.clip((dt - 0.5 * texp) / hw, -1, 1)
    hi = np.clip((dt + 0.5 * texp) / hw, -1, 1)
    v = d["v"].to_numpy()[:, None] if "v" in d else 0.0
    response = (
        (hw / texp)
        * (
            (1 - u - v) * (hi - lo)
            + (u + 2 * v) * mu * (primitive(hi) - primitive(lo))
            - v * mu**2 * ((hi - lo) - (hi**3 - lo**3) / 3)
        )
        / (1 - u * (1 - mu) - v * (1 - mu) ** 2)
    )
    return response @ w


@lru_cache(None)
def kernel():
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "project.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                str(here / "project.cpp"),
                "-o",
                str(path),
            ],
            check=True,
        )
        lib = ct.CDLL(str(path))
        assert lib.load_lens(os.fsencode(here.parent / "lens/grid.bin")) == 1
        fn = lib.project
        fn.argtypes = [
            ct.c_int,
            ct.c_void_p,
            ct.c_int,
            ct.c_void_p,
            ct.c_void_p,
            ct.c_double,
            ct.c_void_p,
        ]
        fn.restype = None
        return fn


def exact_projection(t, texp, w, d):
    re = (
        d.RE_R1
        if "RE_R1" in d
        else np.sqrt(
            8.490e-6
            * d.M2
            * d.a
            * (1 - d.h**2 - d.k**2)
            / (1 + d.k)
            * np.sqrt(1 - d.abs_cos**2)
            * (149597870.7 / 695700)
        )
        / d.R1
    )
    p = np.ascontiguousarray(
        np.c_[
            d.P,
            d.tc,
            d.b,
            d.D_h,
            re,
            d.R2 / d.R1,
            d.u,
            d.v if "v" in d else np.zeros(len(d)),
        ],
        float,
    )
    tt = np.ascontiguousarray(t, float)
    ww = np.ascontiguousarray(w, float)
    out = np.empty(len(d), float)
    kernel()(
        len(d),
        p.ctypes.data,
        len(tt),
        tt.ctypes.data,
        ww.ctypes.data,
        texp,
        out.ctypes.data,
    )
    assert np.isfinite(out).all()
    return out


def quantile(y, w):
    ix = np.argsort(y)
    return np.interp([0.16, 0.50, 0.84], np.cumsum(w[ix]), y[ix])


def run(raw, draws=None, finite=False):
    results = []
    sectors = []
    samples = pd.read_csv(draws or pair / "results/posterior_A4.csv.gz")
    tag = ("bridge_" + draws.name.split(".")[0]) if draws else "bridge"
    if finite:
        tag += "_finite"
    operator = exact_projection if finite else projection
    prepared = []
    for a in stamps(raw):
        data = prepare(a)[2]
        if data is not None:
            prepared.append((a, data))
    for drop in [False, True]:
        num = den = 0.0
        rng = np.random.default_rng(112358)
        null_sum = np.zeros(30000)
        factor = np.zeros(len(samples))
        summary = []
        for a, data in prepared:
            n, d, t, exp, w, null = geometry(a, data, drop)
            null_sum += null[rng.integers(0, len(null), len(null_sum))]
            response = np.concatenate(
                [
                    operator(t, exp, w, samples.iloc[i : i + 1024])
                    for i in range(0, len(samples), 1024)
                ]
            )
            num += n
            den += d
            factor += response
            summary.append(
                dict(
                    drop_short=drop,
                    sector=a.s,
                    signal=n / d,
                    null_scale=d**-0.5,
                    weight=d,
                    median_response=np.median(response / d),
                )
            )
        for item in summary:
            item["weight"] /= den
            sectors.append(item)
        contrast = num / den
        if not drop:
            np.testing.assert_allclose(contrast, 1683.338223, atol=0.01)
        scatter = mad(null_sum / den, scale="normal")
        if not drop:
            np.testing.assert_allclose(scatter, 208.2539382, atol=0.01)
        factor /= den
        peak = samples["peak_phys"].to_numpy() * (1 if draws else 0.9958)
        r = samples["R2"].to_numpy() * (695700 / 6371)
        for label, rad, sigma in (
            [("native", 0.0, 0.0)]
            if draws
            else [
                ("prior", 0.0, 0.0),
                ("large", 1.54, 0.07),
                ("unit", 1.0, 0.08),
                ("compact", 0.76, 0.04),
            ]
        ):
            weight = (
                np.exp(-0.5 * ((r - rad) / sigma) ** 2) if sigma else np.ones(len(r))
            )
            weight /= weight.sum()
            row = dict(
                drop_short=drop,
                radius_case=label,
                r_mean_Rearth=rad,
                r_sigma_Rearth=sigma,
                n_eff=1 / (weight @ weight),
                measured_window_ppm=contrast,
                empirical_scale_ppm=scatter,
            )
            for name, v in [
                ("response", factor),
                ("intrinsic", peak),
                ("window", peak * factor),
            ]:
                row.update(
                    {
                        f"{name}_{q}": y
                        for q, y in zip([16, 50, 84], quantile(v, weight))
                    }
                )
            results.append(row)
    tab = pd.DataFrame(results)
    pd.DataFrame(sectors).to_csv(
        here / f"{tag}_sectors.csv", index=False, float_format="%.8g"
    )
    tab.to_csv(here / f"{tag}.csv", index=False, float_format="%.8g")
    print(tab.round(4).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=pair / "pix3/raw")
    ap.add_argument(
        "--draws",
        type=Path,
        help="Joint samples P [days], tc [BTJD], D_h [hours], b, u, optional v, R2 [solar], peak_phys [ppm, including dilution by the companion]",
    )
    ap.add_argument(
        "--finite",
        action="store_true",
        help="Use finite4::Lens at every exposure, normalised to provided peak_phys. Requires R1 and RE_R1, or orbital elements if RE_R1 is absent.",
    )
    args = ap.parse_args()
    run(args.raw, args.draws, args.finite)
