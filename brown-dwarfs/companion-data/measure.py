"""Measure epsilon Indi Bb relative to Ba from fluxes, without an orbit prior.

The sky transform comes from each image's own WCS. Repeat with a different
profile and a local first moment. Inference uses one point per observing visit.
"""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.optimize import least_squares

from inventory import read, save


def locate(a, inst):
    smooth = gaussian_filter(np.nan_to_num(a), 0.72)
    yy, xx = np.indices(a.shape)
    cond = np.hypot(xx - a.shape[1] / 2, yy - a.shape[0] / 2) < min(a.shape) * 0.42
    sy, sx = np.nonzero((smooth == maximum_filter(smooth, 5)) & cond)
    flux = smooth[sy, sx]
    if not len(flux):
        raise ValueError("no source")
    first = np.argmax(flux)
    r = np.hypot(sx - sx[first], sy - sy[first])
    valid = (r > 4.25) & (r < (0.44 * min(a.shape))) & (flux > 0)
    if not valid.any():
        raise ValueError("no second peak")
    second = np.argmax(flux * valid)
    return np.array([[sx[j], sy[j]] for j in (first, second)]), flux[second] / flux[first]


def estimate(image, seed, inst, model="moffat"):
    """Fit a shared pixel-integrated PSF to the two stellar cores in a stamp."""
    y, x = np.indices(image.shape)
    dx = x[..., None] - seed[:, 0]
    dy = y[..., None] - seed[:, 1]
    d = np.hypot(dx, dy)
    finite = np.isfinite(image)
    rmax = {"NICMOS": 3.7, "ACS": 3.1, "MIRI": 2.8, "NIRSPEC": 3.15}[inst]
    use = finite & (np.min(d, axis=2) <= rmax)
    if use.sum() < 30:
        raise ValueError("few pixels")
    norm = np.max(image[use])
    if not norm > 0:
        raise ValueError("bad peak")
    obs = image[use] / norm
    nearest = np.argmin(d[use], axis=1)
    init = np.array([obs[nearest == j].max() for j in range(2)])
    if min(init) < 0.012:
        raise ValueError("weak companion")
    # Separate local pedestals allow a slightly different sky or PSF halo.
    x0 = x[use]
    y0 = y[use]
    co = np.moveaxis(np.indices((3, 3)), 0, -1).reshape(-1, 2)
    sub = (co - 1) / 3.0
    xc = x0[:, None] - sub[:, 0]
    yc = y0[:, None] - sub[:, 1]
    sig = 0.68 if inst in ("MIRI", "NIRSPEC") else 0.88

    def profile(m):
        ps = m[:4].reshape(2, 2)
        B = m[6]
        C = m[7]
        cross = m[8]
        dum = 0.0
        for j, (xp, yp) in enumerate(ps):
            X = (xc - xp) / B
            Y = (yc - yp) / C
            z = (X * X + Y * Y - 2 * cross * X * Y) / (1 - cross ** 2)
            f = (1 + z / 5.0) ** (-2.5) if model == "moffat" else np.exp(-0.5 * z)
            dum = dum + m[4 + j] * np.mean(f, axis=1)
        return dum + m[9 + nearest]

    wt = np.sqrt(np.maximum(0.055, init[nearest]))
    start = np.r_[seed.ravel(), init * 1.1, sig, sig, 0.0, 0.0, 0.0]

    def loss(m):
        return (profile(m) - obs) / wt

    lo = np.r_[seed.ravel() - 1.6, 0.0, 0.0, 0.25, 0.25, -0.7, -0.08, -0.08]
    hi = np.r_[seed.ravel() + 1.6, 5.0, 5.0, 2.0, 2.0, 0.7, 0.2, 0.2]
    ret = least_squares(loss, start, bounds=(lo, hi), max_nfev=65, ftol=2e-7, xtol=1e-6)
    m = ret.x
    pos = m[:4].reshape(2, 2)
    return (
        pos,
        m[5] / m[4],
        np.sqrt(np.mean(ret.fun ** 2)),
        m[6:8],
        ret.success and not any(ret.active_mask[:6]),
    )


def moments(a, pos, inst):
    # Independently window each photocentre using iterative Gaussian weights.
    y, x = np.indices(a.shape)
    out = []
    width = 1.1 if inst != "NICMOS" else 1.45
    for j, (x0, y0) in enumerate(pos):
        xt, yt = x0, y0
        cen = np.hypot(x - x0, y - y0)
        base = np.nanmedian(a[(cen >= 2.35 * width) & (cen < 3.25 * width)])
        for _ in range(15):
            w = np.nan_to_num(a - base) * np.exp(
                -((x - xt) ** 2 + (y - yt) ** 2) / (2 * width ** 2)
            )
            w[cen > 3.25 * width] = 0.0
            if w.sum() <= 0:
                raise ValueError("centroid")
            xt = np.sum(w * x) / np.sum(w)
            yt = np.sum(w * y) / np.sum(w)
        out.append([xt, yt])
    return np.array(out)


def measure():
    images = np.load("input/image_blocks.npz")
    rows = read("input/image_blocks.csv")
    # Seed both source identities in every spectral block using the broadband
    # median of that detector cube, avoiding swaps at molecular bands.
    seeds = {}
    for r in rows:
        if r["parent"] not in seeds:
            keys = [s["key"] for s in rows if s["parent"] == r["parent"]]
            a = np.ma.masked_invalid(np.stack([images[k] for k in keys]))
            seeds[r["parent"]] = locate(np.ma.median(a, axis=0).filled(0), r["instrument"])
    out = []
    for r in rows:
        a = images[r["key"]].astype(float)
        inst = r["instrument"]
        cd = np.array([float(r[k]) for k in ("ee", "en", "ne", "nn")]).reshape(2, 2)
        seed, peak = seeds[r["parent"]]
        row = {**r, "seed_flux_ratio": peak}
        try:
            cen, ratio, rms, width, ok = estimate(a, seed, inst)
            pos2, _, _, _, ok2 = estimate(a, seed, inst, "gaussian")
            mom = moments(a, seed, inst)
            offsets = [cd @ (p[1] - p[0]) for p in (cen, pos2, mom)]
            east, north = offsets[0]
            sep = np.hypot(east, north)
            alt, moment = offsets[1:]
            row.update(
                xa=cen[0, 0],
                ya=cen[0, 1],
                xb=cen[1, 0],
                yb=cen[1, 1],
                flux_ratio=ratio,
                fit_rms=rms,
                wx=width[0],
                wy=width[1],
                east_mas=east,
                north_mas=north,
                sep_mas=sep,
                pa_deg=np.degrees(np.arctan2(east, north)) % 360,
                gauss_east=alt[0],
                gauss_north=alt[1],
                moment_east=moment[0],
                moment_north=moment[1],
            )
            row.update(
                status="use"
                if ok and ok2 and rms < 0.12 and 0.025 < ratio < 2.0 and peak > 0.02
                else "unstable fit or faint"
            )
        except (ValueError, FloatingPointError) as ex:
            row.update(status=str(ex))
        out.append(row)
    save("results/image_measures.csv", out)
    df = pd.DataFrame(out)
    print(df.groupby(["instrument", "status"]).size())
    df = df[df.status == "use"].copy()
    df.mjd = df.mjd.astype(float)
    df["night"] = np.floor(df.mjd).astype(int)
    print(
        df.groupby(["night", "band"])[
            [
                "sep_mas",
                "pa_deg",
                "east_mas",
                "north_mas",
                "gauss_east",
                "gauss_north",
                "moment_east",
                "moment_north",
                "flux_ratio",
            ]
        ]
        .median()
        .round(2)
        .to_string()
    )


if __name__ == "__main__":
    measure()
