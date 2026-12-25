"""Measure both detector cores independently of the wide-orbit prediction.

Use an elliptical Moffat with robust loss and a sloping local sky. Fit the
inner core also with a Gaussian, and measure a windowed moment as a check.
The orbit fit uses one estimate per date. Split stacks and repeated filters
do not increase its sample size.
"""
import argparse
import json

import numpy as np
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

from indi_detector import CACHE, R
from inventory import read, save, sha

Y, X = np.mgrid[-R : R + 1, -R : R + 1]
D = np.hypot(X, Y)


def fit_core(stamp, sigma, rad, gaussian=False):
    mask = (D <= rad) & np.isfinite(stamp)
    x, y = X[mask], Y[mask]
    vals = stamp[mask].astype(float)
    bg = np.median(vals[np.hypot(x, y) > rad * 0.77])
    top = np.max(median_filter(stamp.astype(float), size=3)[D <= 3.2]) - bg
    if not np.isfinite(top) or top < 2.0 * sigma or np.sum(mask) < 36:
        return None
    noise = max(float(sigma), 0.012 * top)
    v = (vals - bg) / top
    # Fixed beta is less degenerate with the core width than a free power for
    # the undersampled and frequently low-S/N secondary.
    beta = 2.5
    fac = np.log(2.0) if gaussian else 2.0 ** (1.0 / beta) - 1.0

    def ij(p):
        a, b, wx, wy, c, s, o, g, h = p
        dx = (x - a) / wx
        dy = (y - b) / wy
        d = fac * (dx * dx + dy * dy + 2.0 * c * dx * dy)
        t = np.exp(-d) if gaussian else (1.0 + d) ** (-beta)
        m = t * s
        e = m + o + g * x + h * y - v
        amp = 2.0 * fac * m if gaussian else 2.0 * fac * beta * m / (1.0 + d)
        j1 = amp * (dx + c * dy) / wx
        j2 = amp * (dy + c * dx) / wy
        return (
            e,
            np.column_stack([j1, j2, j1 * dx, j2 * dy, -amp * dx * dy, t, np.ones_like(x), x, y]),
        )

    st = [0.0, 0.0, 1.9, 1.9, 0.0, 1.2, 0.0, 0.0, 0.0]
    sol = least_squares(
        lambda p: ij(p)[0],
        st,
        jac=lambda p: ij(p)[1],
        bounds=(
            [-3.6, -3.6, 0.58, 0.58, -0.8, 0.1, -2.0, -0.2, -0.2],
            [3.6, 3.6, 9.0, 9.0, 0.8, 5.0, 2.0, 0.2, 0.2],
        ),
        loss="soft_l1",
        f_scale=noise / top,
        ftol=2.0e-7,
        xtol=2.0e-7,
        max_nfev=55,
    )
    z = sol.x
    e, _ = ij(z)
    mad = 1.4826 * np.median(abs(e - np.median(e)))
    cov = np.linalg.pinv(sol.jac.T @ sol.jac, hermitian=True) * max(noise / top, mad) ** 2
    metric = np.array(
        [[1.0 / z[2] ** 2, z[4] / (z[2] * z[3])], [z[4] / (z[2] * z[3]), 1.0 / z[3] ** 2]]
    )
    widths = 2.0 / np.sqrt(np.linalg.eigvalsh(metric))
    maximum = z[5] * top
    return dict(
        x=z[0],
        y=z[1],
        fwhm=np.sqrt(widths.prod()),
        elong=widths[0] / widths[1],
        sn=maximum / max(mad * top, sigma),
        height=maximum,
        noise=mad * top,
        std=np.sqrt(0.5 * np.trace(cov[:2, :2])),
        success=sol.success,
        cx=z[6] * top + bg,
        mx=z[7] * top,
        my=z[8] * top,
    )


def moment(stamp, r):
    x, y = r["x"], r["y"]
    s = np.clip(0.72 * r["fwhm"], 1.4, 4.0)
    z = stamp - r["cx"] - r["mx"] * X - r["my"] * Y
    v = np.clip(z, -0.12 * r["height"], 1.5 * r["height"])
    for j in range(4):
        weights = np.exp(-0.5 * ((X - x) ** 2 + (Y - y) ** 2) / s ** 2) * v
        weights[D > min(11.0, 3.5 * s)] = 0.0
        d = weights.sum()
        if d <= 0:
            return np.array([1.0e6, 1.0e6])
        x, y = (weights * X).sum() / d, (weights * Y).sum() / d
    return np.array([x, y])


def estimate(row, images):
    r = row
    cal = str(r["standard"]) == "True"
    band = r["band"]
    dx = float(r["x2"]) - float(r["x1"])
    dy = float(r["y2"]) - float(r["y1"])
    out = dict(
        key=r["key"],
        date=r["date"],
        band=band,
        control=r["control"],
        standard=r["standard"],
        included=False,
        reason="",
        x1=r["x1"],
        y1=r["y1"],
        x2=r["x2"],
        y2=r["y2"],
    )
    if not int(float(r["pairs"])):
        out["reason"] = "No pair"
        return out
    rad = np.clip(np.hypot(dx, dy) * 0.42, 4.2, 9.5)
    sig = float(r["noise_pix"])
    stars = [fit_core(i, sig, rad) for i in images]
    g = [fit_core(i, sig, min(rad, 5.5), True) for i in images]
    if any(q is None or not q["success"] for q in stars + g):
        out["reason"] = "Core fit failed"
        return out
    first, second = stars

    def offsets(z):
        return np.array([[q["x"], q["y"]] for q in z])

    def vector(z):
        return np.array([dx, dy]) + z[1] - z[0]

    m = vector(offsets(stars))
    check = vector(offsets(g))
    other = vector([moment(i, q) for i, q in zip(images, stars)])
    ratios = second["height"] / first["height"]
    vector_err = np.hypot(first["std"], second["std"])
    spread = np.linalg.norm(m - check)
    moment_err = np.linalg.norm(m - other)
    height = min(r["sn"] for r in stars)
    fwhm = max(r["fwhm"] for r in stars)
    asym = max(r["elong"] for r in stars)
    drift = max(abs(offsets(stars)).flatten())
    reasons = []
    if height < (15.0 if cal else 11.0):
        reasons.append("weak secondary")
    if fwhm > (12.0 if cal else 10.0) or min(q["fwhm"] for q in stars) < 1.45:
        reasons.append("width")
    if asym > 2.15:
        reasons.append("elongation")
    lo, hi = (0.15, 3.0) if cal else ((0.12, 0.82) if band == "J" else (0.045, 0.52))
    if not lo < ratios < hi:
        reasons.append("peak ratio")
    if drift > 2.8:
        reasons.append("centroid offset")
    if spread > (0.95 if cal else 0.55) or moment_err > (1.25 if cal else 0.95):
        reasons.append("centroid disagreement")
    if vector_err > (0.4 if cal else 0.32):
        reasons.append("fit uncertainty")
    cd = np.array([float(r[k]) for k in ["ee", "en", "ne", "nn"]]).reshape(2, 2)
    rough = cd @ m
    out.update(
        included=not reasons,
        reason=" | ".join(reasons),
        offset_x1=first["x"],
        offset_y1=first["y"],
        dx=m[0],
        dy=m[1],
        gauss_dx=check[0],
        gauss_dy=check[1],
        moment_dx=other[0],
        moment_dy=other[1],
        amplitude_ratio=ratios,
        sn=height,
        fwhm=fwhm,
        elong=asym,
        profile_diff=spread,
        moment_diff=moment_err,
        formal_px=vector_err,
        sep_pix=np.linalg.norm(m),
        header_sep=np.linalg.norm(rough),
        header_pa=np.rad2deg(np.arctan2(*rough)) % 360.0,
        center_x=float(r["x1"]) + first["x"] - float(r["offset_x"]),
        center_y=float(r["y1"]) + first["y"] - float(r["offset_y"]),
    )
    return out


def main(pilot):
    if pilot:
        rows = []
        for p in sorted(CACHE.glob("*.json")):
            q = p.with_name(p.stem + ".fitsum")
            sig = sha(__file__) + sha(p)
            if q.exists() and json.loads(q.read_text())["sig"] == sig:
                z = json.loads(q.read_text())["fit"]
            else:
                with np.load(p.with_suffix(".npz")) as a:
                    z = [
                        estimate(r, k)
                        for r, k in zip(json.loads(p.read_text())["entries"], a["cuts"])
                    ]
                q.write_text(json.dumps(dict(sig=sig, fit=z), default=lambda t: t.item()))
            rows.extend(z)
            print(
                p.stem,
                len(z),
                sum(r["included"] for r in z),
                np.round([r["header_sep"] for r in z if r["included"]], 2),
                flush=True,
            )
        save("scratch/ibfits.csv", rows)
        return
    out = []
    for name in ("indi_detector", "indi_calibrator"):
        meta = read("input/" + name + ".csv")
        with np.load("input/" + name + ".npz") as data:
            windows = data["windows"]
            assert len(meta) == len(windows)
            for j, (r, x) in enumerate(zip(meta, windows)):
                out.append(estimate(r, x))
                if j % 50 == 49:
                    print(name, j + 1, flush=True)
    save("results/indi_psf.csv", out)
    print("Calibrators and target exposures", sum(x["included"] for x in out), len(out), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    main(p.parse_args().pilot)
