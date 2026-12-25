"""Register Ba and Bb directly to check profile bias in the wider NACO data.

Only the science system is sufficiently compact to assume a similar PSF.
A constant and two background gradients are fit for each registration.
A forward/reverse check diagnoses attenuation and interpolation uncertainty.
"""
import argparse
import json

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter, spline_filter
from scipy.optimize import least_squares

from indi_detector import CACHE, R
from indi_psf import D, X, Y
from inventory import read, save, sha


def denoise(w, s):
    local = median_filter(w, size=3)
    # Remove isolated defects relative to local gradients, before subpixel interpolation.
    scale = gaussian_filter(abs(w - local), 1.8)
    hot = abs(w - local) > np.maximum(8.0 * s, 10.0 * scale)
    a = np.where(hot, local, w)
    return gaussian_filter(a, 0.85)


def solve(image, other, rel, ratio, radius, noise):
    select = D <= radius
    u, v = X[select], Y[select]
    a = image[select]
    b = spline_filter(other, order=3)

    def res(p, whole=False):
        t = map_coordinates(b, [v + R + p[1], u + R + p[0]], order=3, prefilter=False)
        q = a * p[2] + p[3] + p[4] * u + p[5] * v
        if whole:
            return q, t
        return (q - t) / noise

    start = np.r_[rel, ratio, np.median(other) - ratio * np.median(image), 0.0, 0.0]
    fit = least_squares(
        res,
        start,
        bounds=(
            [-4.5, -4.5, 0.01, -np.inf, -np.inf, -np.inf],
            [4.5, 4.5, 25.0, np.inf, np.inf, np.inf],
        ),
        loss="soft_l1",
        f_scale=1.25,
        x_scale="jac",
        ftol=1.0e-7,
        xtol=1.0e-7,
        max_nfev=45,
    )
    model, data = res(fit.x, True)
    err = fit.fun
    mad = 1.4826 * np.median(abs(err - np.median(err)))
    corr = np.corrcoef(model, data)[0, 1]
    sigma = np.sqrt(
        0.5 * np.trace(np.linalg.pinv(fit.jac.T @ fit.jac, hermitian=True)[:2, :2])
    ) * max(1.0, mad)
    return fit.x[:2], fit.x[2], corr, sigma, fit.success


def measure(r, s, x):
    out = dict(key=r["key"], date=r["date"], band=r["band"], control=r["control"], accepted=False)
    if not s.get("header_sep") or float(s["header_sep"]) < 270.0 or float(s["sn"]) < 3.5:
        return dict(**out, reason="No isolated usable pair")
    noise = float(r["noise_pix"])
    radius = min(12.0, float(s["sep_pix"]) * 0.39)
    gap = np.array([float(r["x2"]) - float(r["x1"]), float(r["y2"]) - float(r["y1"])])
    separate = np.array([float(s["dx"]), float(s["dy"])])
    rel = separate - gap
    if abs(rel).max() >= 4.4:
        return dict(**out, reason="Large initial offset")
    ratio = np.clip(float(s["amplitude_ratio"]), 0.10, 1.0)
    a, b = [denoise(i.astype(float), noise) for i in x]
    # Propagate the two noise terms after smoothing at 0.85 px. Retain
    # exposure scatter when combining images, rather than a pixel-only error.
    sigma = 0.4 * noise * np.hypot(1.0, ratio)
    f, k, u, s1, ok1 = solve(a, b, rel, ratio, radius, sigma)
    g, l, v, s2, ok2 = solve(b, a, -rel, 1.0 / ratio, radius, sigma / ratio)
    q = gap + 0.5 * (f - g)
    d = np.linalg.norm(q - separate)
    inv = np.linalg.norm(f + g)
    ratio = (k / l) ** 0.5
    sn = float(s["sn"])
    trouble = []
    if not (ok1 and ok2):
        trouble.append("optimizer")
    if sn < 6.0:
        trouble.append("S/N")
    if min(u, v) < 0.94:
        trouble.append("correlation")
    if inv > 0.45 or d > 0.53:
        trouble.append("centroid shift")
    if max(s1, s2) > 0.34:
        trouble.append("formal error")
    low, high = (0.24, 0.72) if r["band"] == "J" else (0.07, 0.40)
    if not low <= ratio <= high:
        trouble.append("ratio")
    if float(s["fwhm"]) > 15.0 or float(s["elong"]) > 2.2:
        trouble.append("PSF")
    if max(abs(f).max(), abs(g).max()) > 3.6:
        trouble.append("offset")
    out.update(
        reason=" | ".join(trouble),
        accepted=not trouble,
        dx=q[0],
        dy=q[1],
        forward_x=f[0],
        forward_y=f[1],
        reverse_x=g[0],
        reverse_y=g[1],
        correlation=min(u, v),
        ratio=ratio,
        sn=sn,
        formal=max(s1, s2),
        profile_diff=d,
        reverse_diff=inv,
        sep_pix=np.linalg.norm(q),
    )
    return out


def main(pilot):
    if pilot:
        rows = []
        for p in sorted(CACHE.glob("ib_*.fitsum")):
            base = p.with_suffix(".json")
            target = p.with_suffix(".regsum")
            code = sha(p) + sha(__file__)
            if target.exists() and json.loads(target.read_text())["signature"] == code:
                fits = json.loads(target.read_text())["rows"]
            else:
                meta = json.loads(base.read_text())["entries"]
                psf = json.loads(p.read_text())["fit"]
                with np.load(p.with_suffix(".npz")) as a:
                    fits = [measure(r, s, w) for r, s, w in zip(meta, psf, a["cuts"])]
                target.write_text(
                    json.dumps(dict(signature=code, rows=fits), default=lambda t: t.item())
                )
            rows += fits
            print(
                p.stem,
                sum(r["accepted"] for r in fits),
                np.round([r["sep_pix"] * 13.26 for r in fits if r["accepted"]], 2),
                flush=True,
            )
        save("scratch/ib_register.csv", rows)
        return
    meta = read("input/indi_detector.csv")
    profiles = {a["key"]: a for a in read("results/indi_psf.csv")}
    with np.load("input/indi_detector.npz") as d:
        windows = d["windows"]
    assert len(windows) == len(meta)
    fits = [measure(a, profiles[a["key"]], w) for a, w in zip(meta, windows)]
    save("results/indi_registration.csv", fits)
    print(sum(r["accepted"] for r in fits), len(fits))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    main(p.parse_args().pilot)
