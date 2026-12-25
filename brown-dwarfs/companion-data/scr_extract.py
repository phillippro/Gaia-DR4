"""Assess B's spectral information with profile fits to the CRIRES detector images."""
import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

from inventory import read, save

HALF = 23
X = np.arange(-HALF, HALF + 1, dtype=float)


def mad(x, axis=None):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x, axis=axis, keepdims=True)), axis=axis)


def prepare():
    arrays = []
    meta = []
    for row in read("input/scr_spectra.csv"):
        with np.load(Path("scratch", row["pair"] + "_nod.npz")) as z:
            for j, (d, w) in enumerate(zip(z["diff"], z["w"])):
                im = d * float(row["sign"])
                if np.max(abs(im)) == 0.0:
                    continue
                p = np.nanmedian(im[:, 35:-35], axis=1)
                center = np.nanargmax(gaussian_filter1d(p, 1.1))
                assert HALF < center < len(im) - HALF, (row["key"], j, center)
                arrays.append(im[center - HALF : center + HALF + 1, :].astype("f4"))
                meta.append(
                    dict(key=row["key"], chip=j + 1, center=center, start_nm=w[0], end_nm=w[-1])
                )
    save("input/scr_stripes.csv", meta)
    np.savez_compressed("input/scr_stripes.npz", im=np.stack(arrays))
    print("Stored", len(meta), "stripes", flush=True)


def profile_fit(x, z, dy, large):
    # A Moffat core with an empirical power-law index and a common profile for B.
    v = np.nanmedian(z, axis=1)
    peak = np.argmax(np.where(abs(x) < 8, v, -np.inf))
    noise = np.nanmedian(mad(z[abs(x) > 18], axis=0))
    h = v[peak] - np.median(v[abs(x) > 18])
    sign = np.sign(dy)
    if h <= 0 or not np.isfinite(h):
        raise ValueError("No primary peak")
    scale = max(0.003, noise / np.sqrt(z.shape[1]) / h)

    def calc(b):
        center, s, g, p, q, m, k = b
        star = lambda d: (1.0 + (d / s) ** 2) ** (-g)
        return p * star(x - center) + q * star(x - center - dy) + m * x + k

    def fun(b):
        return (calc(b) - v / h) / scale

    r = least_squares(
        fun,
        [x[peak], 4.5 if large else 2.5, 2.0, 1.0, 0.02, 0.0, 0.0],
        bounds=([-9.0, 0.7, 1.02, 0.1, -0.25, -0.08, -0.5], [9.0, 13.0, 5.0, 2.0, 0.35, 0.08, 0.5]),
        loss="soft_l1",
        f_scale=2.0,
        max_nfev=70,
    )
    c, s, g = r.x[:3]
    return c, s, g, r.x[4] / r.x[3], float(mad(fun(r.x))), noise, sign


def smooth(x, t, y, k):
    keep = np.isfinite(y)
    for _ in range(3):
        model = np.polyfit(t[keep], y[keep], k)
        delta = y - np.polyval(model, t)
        keep = abs(delta - np.median(delta)) <= max(0.04, 3.5 * mad(delta))
        if keep.sum() < k + 2:
            break
    return np.polyval(model, x), mad(delta)


def extract(data, dy, large=False):
    x = np.linspace(-1.0, 1.0, data.shape[1])
    chunks = np.array_split(np.arange(32, len(x) - 32), 8)
    pars = np.array([profile_fit(X, data[:, i], dy, large) for i in chunks])
    t = np.array([np.mean(x[i]) for i in chunks])
    loc, scatter = smooth(x, t, pars[:, 0], 2)
    # Smooth only the measured FWHM. Profile exponents and widths covary strongly.
    hw = pars[:, 1] * np.sqrt(2.0 ** (1.0 / pars[:, 2]) - 1.0)
    fwhm, _ = smooth(x, t, 2.0 * hw, 1)
    fwhm = np.clip(fwhm, 1.3, 10.0)
    gamma = np.median(pars[:, 2])
    width = fwhm * 0.5 / np.sqrt(2.0 ** (1.0 / gamma) - 1.0)
    u = X[None, :] - loc[:, None]
    p = lambda y: (1.0 + (y / width[:, None]) ** 2) ** (-gamma)
    a, b, c = p(u), p(u - dy), p(u + dy)
    da = a * u / (width[:, None] ** 2 + u ** 2)
    ds = da * u
    D = np.stack([a, b, c, da, ds, u / 20.0, np.ones_like(u)], axis=-1)
    # Pixel-by-pixel solutions for both sides. Fit A gradients and a local tilted background.
    f = data.T
    sigma = max(0.01, float(np.median(pars[:, 5])))
    f = np.nan_to_num(f, nan=0.0)
    var = sigma ** 2 + np.maximum(0.0, np.median(pars[:, 5])) ** 2 * 0.10
    wt = np.ones_like(f) / var
    for _ in range(3):
        W = D.transpose(0, 2, 1) * wt[:, None]
        cov = np.linalg.pinv(W @ D, rcond=1.0e-10, hermitian=True)
        beta = (cov @ (W @ f[:, :, None]))[:, :, 0]
        model = (D @ beta[:, :, None])[:, :, 0]
        err = f - model
        # The primary's core fluctuates more than sky. Suppress cosmic rays.
        lim = np.sqrt(var + (0.036 * abs(model)) ** 2)
        wt = (1.0 / lim ** 2) / np.maximum(1.0, abs(err) / (4.0 * lim)) ** 2
    core = beta[:, 0]
    comp, mirror = beta[:, 1], beta[:, 2]
    z = comp - mirror
    sa = np.sqrt(np.maximum(0.00001, cov[:, 0, 0]))
    sb = np.sqrt(np.maximum(0.00001, cov[:, 1, 1]))
    sz = np.sqrt(np.maximum(0.00001, cov[:, 1, 1] + cov[:, 2, 2] - 2.0 * cov[:, 1, 2]))

    def sn(a, e):
        q = slice(60, -60)
        return np.median(a[q]) / max(1.0e-5, np.median(e[q]), mad(np.diff(a[q])) / np.sqrt(2.0))

    return (
        np.array([core, sa, comp, sb, mirror, z, sz]),
        dict(
            y=np.median(loc),
            slope=loc[-1] - loc[0],
            trace_scatter=scatter,
            fwhm=np.median(fwhm),
            power=gamma,
            pixel_noise=sigma,
            flux_ratio=np.median(comp) / np.median(core),
            ratio_subtracted=np.median(z) / np.median(core),
            sn_A=sn(core, sa),
            sn_B=sn(comp, sb),
            sn_diff=sn(z, sz),
        ),
    )


def main():
    data = np.load("input/scr_stripes.npz")["im"].astype(float)
    meta = read("input/scr_stripes.csv")
    pos = {r["key"]: r for r in read("results/scr_traces.csv")}
    exposure = {r["key"]: r for r in read("input/scr_spectra.csv")}
    out = []
    spec = []
    for r, d in zip(meta, data):
        key = r["key"]
        a = exposure[key]
        g = pos[key]
        dy = float(g["dy"])
        arr, row = extract(d, dy, a["date"].startswith("2012"))
        out.append(
            dict(
                **r,
                nod=a["nod"],
                date=a["date"],
                setting=a["setting"],
                bary=a["bary"],
                dy=dy,
                **row
            )
        )
        spec.append(arr)
        if len(out) % 4 == 0:
            print(key, "S/N B", *[round(x["sn_B"], 1) for x in out[-4:]], flush=True)
    save("results/scr_chips.csv", out)
    np.savez_compressed("scratch/scr_spec.npz", spectra=np.stack(spec))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    if ap.parse_args().prepare:
        prepare()
    else:
        main()
