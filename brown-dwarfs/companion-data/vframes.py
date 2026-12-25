"""Re-register public VISTA tiles on propagated Gaia field objects.

The two science components never define the coordinate transformation.
Positions are measured relative to a propagated five-parameter prediction.
"""
import json
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from inventory import FOCUS, read, save
from orbits import JD, YR

warnings.filterwarnings("ignore", category=FITSFixedWarning)


def parallax(mjd, ra, dec):
    t = Time(mjd, scale="utc", format="mjd")
    a, b = np.deg2rad([ra, dec])
    x, y, z = get_body_barycentric("earth", t).xyz.value
    return (
        t.tcb.jd - JD,
        np.sin(a) * x - np.cos(a) * y,
        (np.cos(a) * x + np.sin(a) * y) * np.sin(b) - np.cos(b) * z,
    )


def sky(c, mjd):
    col = lambda k: np.array([float(r[k] or 0) for r in c])
    ra, dec = col("ra"), col("dec")
    yr, p, q = parallax(mjd, ra, dec)
    dx = yr / YR * col("pmra") + p * col("parallax")
    dy = yr / YR * col("pmdec") + q * col("parallax")
    return ra + dx / (3.6e6 * np.cos(np.deg2rad(dec))), dec + dy / 3.6e6


def centroid(a, x, y, kind, science=False):
    i, j = round(x), round(y)
    cut = a[j - 5 : j + 6, i - 5 : i + 6].astype(float)
    if cut.shape != (11, 11) or not np.isfinite(cut).all():
        return
    border = np.r_[cut[0, :], cut[-1, :], cut[1:-1, 0], cut[1:-1, -1]]
    base = np.median(border)
    noise = max(1.0, 1.4826 * np.median(abs(border - base)))
    z = cut - base
    peak = z[3:8, 3:8].max()
    if peak < noise * (4 if science else 7):
        return
    yy, xx = np.indices(cut.shape) - 5
    ok = xx ** 2 + yy ** 2 <= 25
    X = xx[ok]
    Y = yy[ok]
    Z = z[ok] / peak

    def fun(p):
        dx, dy, wx, wy, mag, b, gx, gy = p
        d = ((X - dx) / wx) ** 2 + ((Y - dy) / wy) ** 2
        psf = np.exp(-d / 2) if kind == "gauss" else (1 + d * 0.27) ** (-3.0)
        return b + gx * X + gy * Y + mag * psf - Z

    k = np.unravel_index(z[3:8, 3:8].argmax(), (5, 5))
    params = [k[1] - 2.0, k[0] - 2.0, 1.1, 1.1, 1.0, 0.0, 0.0, 0.0]
    res = least_squares(
        fun,
        params,
        bounds=(
            [-2.8, -2.8, 0.42, 0.42, 0.4, -0.5, -0.2, -0.2],
            [2.8, 2.8, 3.0, 3.0, 3.0, 0.5, 0.2, 0.2],
        ),
        loss="soft_l1",
        f_scale=max(0.05, noise / peak),
        max_nfev=80,
    )
    dx, dy, wx, wy, scale, _, _, _ = res.x
    rms = np.sqrt(np.mean(res.fun ** 2))
    fwhm = (
        2 * np.sqrt(wx * wy) * ((2 ** (1 / 3) - 1.0) / 0.27) ** 0.5
        if kind != "gauss"
        else 2.35482 * np.sqrt(wx * wy)
    )
    stored = peak + base
    centered = np.hypot(dx + i - x, dy + j - y)
    good = (
        res.success
        and 0.52 < min(wx, wy)
        and max(wx, wy) < 2.55
        and max(wx / wy, wy / wx) < 1.65
        and rms < 0.19
        and centered < 2.1
        and stored < 33000
    )
    return dict(
        cx=i + dx,
        cy=j + dy,
        raw_peak=stored,
        contrast=peak / noise,
        fwhm_px=fwhm,
        miscentering=centered,
        profile_rms=rms,
        shape_ok=int(good),
    )


def robust(z):
    return 1.4826 * np.median(abs(z - np.median(z, axis=0)), axis=0)


def frame(p):
    j = int(p.name.split("_")[1])
    cat = read("raw/vista_field_%d.csv" % j)
    plan = json.loads(Path("queries", p.stem + ".json").read_text())
    s, ref = plan["targets"]
    assert s == FOCUS[j] and {s, ref} <= set(r["source_id"] for r in cat)
    with fits.open(p) as f:
        h = f[1].header
        mjd = (
            h["MJD-OBS"]
            + float(f[0].header["EXPTIME"] if p.name.startswith("paw_") else h["EXPTIME"])
            / 172800.0
        )
        band = h.get("FILTER") or f[0].header["FILTER"]
        a = f[1].data.astype(float)
        w = WCS(h, naxis=2)
        x, y = w.all_world2pix(*sky(cat, mjd), 0)
        sep = cKDTree(np.c_[x, y]).query(np.c_[x, y], k=2)[0][:, 1]
        case = []
        for k, r in enumerate(cat):
            sid = r["source_id"]
            target = sid == s
            primary = sid == ref
            if not (target or primary) and (
                not r["pmra"] or not r["ruwe"] or float(r["ruwe"]) > 1.4 or sep[k] < 6.5
            ):
                continue
            if not (6 < x[k] < a.shape[1] - 6 and 6 < y[k] < a.shape[0] - 6):
                continue
            for model in ["moffat", "gauss"]:
                z = centroid(a, x[k], y[k], model, target or primary)
                if not z:
                    continue
                case.append(
                    dict(
                        dp_id=plan["dp_id"],
                        filename=p.name,
                        target_id=s,
                        source_id=sid,
                        mjd=mjd,
                        band=band,
                        role="target" if target else "primary" if primary else "field",
                        profile=model,
                        px=x[k],
                        py=y[k],
                        nearest_px=sep[k],
                        **z
                    )
                )
        return case


def plates(measures):
    groups = defaultdict(list)
    for a in measures:
        groups[a["dp_id"], a["profile"]].append(a)
    out = []
    stars = []
    for (dp, profile), rows in groups.items():
        path = "raw/" + rows[0]["filename"]
        w = WCS(fits.getheader(path, 1), naxis=2)
        # Measured minus predicted as tangent offsets including the local WCS orientation.
        toSky = lambda x, y: w.all_pix2world(
            np.array([[float(r[x]), float(r[y])] for r in rows]), 0
        )
        true = toSky("px", "py")
        diff = (toSky("cx", "cy") - true) * 3.6e6
        diff[:, 0] *= np.cos(np.deg2rad(true[:, 1]))
        x = np.array(
            [[1.0, (float(r["px"]) - 150) / 100, (float(r["py"]) - 150) / 100] for r in rows]
        )
        field = np.array([r["role"] == "field" and bool(int(r["shape_ok"])) for r in rows])
        if field.sum() < 6:
            continue
        use = field.copy()
        for _ in range(8):
            co = np.linalg.lstsq(x[use], diff[use], rcond=None)[0]
            resid = diff - x @ co
            cut = np.clip(robust(resid[use]), 7.0, 65.0)
            new = field & (
                np.linalg.norm((resid - np.median(resid[use], axis=0)) / cut, axis=1) < 3.25
            )
            if new.sum() < 6 or np.all(new == use):
                break
            use = new
        co = np.linalg.lstsq(x[use], diff[use], rcond=None)[0]
        e = diff - x @ co
        lev = np.sum((x @ np.linalg.inv(x[use].T @ x[use])) * x, axis=1)
        loo = e[use] / (1 - lev[use])[:, None]
        scatter = np.sqrt(np.mean(loo ** 2, axis=0))
        medf = np.median([float(r["fwhm_px"]) for r, good in zip(rows, use) if good])
        for i, r in enumerate(rows):
            if use[i]:
                stars.append(
                    {
                        k: r[k]
                        for k in (
                            "dp_id",
                            "target_id",
                            "source_id",
                            "profile",
                            "mjd",
                            "band",
                            "contrast",
                        )
                    }
                    | dict(dx_loo=e[i, 0] / (1.0 - lev[i]), dy_loo=e[i, 1] / (1.0 - lev[i]))
                )
            if r["role"] == "field":
                continue
            ok = (
                int(r["shape_ok"])
                and 0.66 < float(r["fwhm_px"]) / medf < 1.42
                and float(r["contrast"]) > 6
                and max(abs(e[i])) < 350
                and max(scatter) < 120
            )
            offset = diff[i] - np.median(diff[use], axis=0)
            out.append(
                dict(
                    **r,
                    register=int(use.sum()),
                    scatter_e=scatter[0],
                    scatter_n=scatter[1],
                    field_fwhm=medf,
                    leverage=lev[i],
                    east=e[i, 0],
                    north=e[i, 1],
                    shift_e=offset[0],
                    shift_n=offset[1],
                    admit=int(ok)
                )
            )
    return out, stars


def run(partial=False, paw=False):
    tag = "paw" if paw else "vista"
    pattern = "paw_*.fits" if paw else "vcut_*.fits"
    dest = "scratch/" if partial else "results/"
    measures = []
    files = sorted(Path("raw").glob(pattern))
    for p in files:
        cache = Path("scratch") / (p.stem + ".csv")
        if not cache.exists():
            zs = frame(p)
            if zs:
                save(cache, zs)
        if cache.exists():
            measures += read(cache)
        print(p, len(measures), flush=True)
    out, stars = plates(measures)
    save(dest + tag + "_plates.csv", out)
    save(dest + tag + "_field.csv", stars)
    if not partial:
        assert len(files) == len(list(Path("queries").glob(pattern.replace(".fits", ".json"))))
        save("input/" + tag + "_centroids.csv", measures)


if __name__ == "__main__":
    run("--partial" in sys.argv, "--paw" in sys.argv)
