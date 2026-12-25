"""Optional preparation of compact FORS2 target and Gaia reference-star cutouts.

Use only coarse pair coordinates for finding the postage stamps. No prior on
the PA or the relative position of Bb is used. Positions in zero-based pixels.
"""
import argparse
import json
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils.exceptions import AstropyWarning
from scipy.ndimage import gaussian_filter, maximum_filter

from indi_extra_input import BA, BB
from inventory import read, save, sha
from scr_images import plane_data

CACHE = Path("scratch/fors_cuts")
RAD = 180.0 / np.pi * 3.6e6
FIELD = 17
OBJECT = 31


def grid(ra, dec):
    a, d = np.deg2rad([ra, dec])
    east = np.column_stack((-np.sin(a), np.cos(a), np.zeros_like(a)))
    n = np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))
    north = np.cross(n, east)
    return n, east, north


@lru_cache(None)
def field(dr):
    z = read("raw/fors_field%d.csv" % dr)
    z = [r for r in z if r["pmra"] and r["pmdec"] and r["parallax"] and r["phot_g_mean_mag"]]
    t = lambda k: np.array([float(r[k]) for r in z])
    v, e, n = grid(t("ra"), t("dec"))
    pm = t("pmra")[:, None] * e + t("pmdec")[:, None] * n
    return z, v, pm, t("ref_epoch"), t("parallax")


def sphere(dr, year, earth):
    z, v, pm, epoch, plx = field(dr)
    w = v + ((year - epoch)[:, None] * pm - plx[:, None] * earth) / RAD
    return z, w / np.linalg.norm(w, axis=1)[:, None]


def tangent(unit, ra, dec):
    u, e, n = grid(ra, dec)
    return (unit @ np.row_stack((e, n)).T) * RAD / (unit @ u.T)


def crop(a, xy, r):
    x, y = map(int, xy)
    w = a[y - r : y + r + 1, x - r : x + r + 1]
    assert w.shape == (2 * r + 1, 2 * r + 1)
    return w


def translate(a, stars):
    # Find a WCS translation on a smoothed downsample. The local plate fit
    # below uses the original pixels and a new independent transform.
    h, w = np.array(a.shape) // 3
    im = a[: h * 3, : w * 3].reshape(h, 3, w, 3).mean(axis=(1, 3))
    smooth = gaussian_filter(im, 1.0)
    peaks = smooth - gaussian_filter(im, 6.0)
    y, x = np.nonzero((peaks == maximum_filter(peaks, 5)) & (peaks > 23.0))
    order = np.argsort(-peaks[y, x])[:520]
    x, y = x[order], y[order]
    xy = 3 * np.column_stack([x, y]) + 1
    diff = (xy[:, None, :] - stars[None, :, :]).reshape(-1, 2)
    hist, ex, ey = np.histogram2d(*diff.T, bins=np.arange(-202, 204, 4))
    row, col = np.unravel_index(np.argmax(gaussian_filter(hist, 1.2)), hist.shape)
    coarse = np.array([ex[row] + 2, ey[col] + 2])
    delta = diff[np.linalg.norm(diff - coarse, axis=1) < 10]
    if len(delta) < 7:
        raise ValueError(("Too few predicted reference stars", len(delta)))
    return np.median(delta, axis=0), len(delta)


def peak(a, est, r):
    pix = np.rint(est).astype(int)
    q = crop(a, pix, r + 4).astype(float)
    h = gaussian_filter(q, 1.4)[4:-4, 4:-4]
    y, x = np.unravel_index(h.argmax(), h.shape)
    return pix + np.array([x - r, y - r])


def extract(row, p):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", AstropyWarning)
        h, a, _, n = plane_data(p)
    assert n == 1 and h["INSTRUME"] == "FORS2" and a.shape[1] == 4096
    assert h["ESO DET CHIP1 ID"] == "CCID20-14-5-3" and float(h["CRPIX2"]) < 600
    assert abs(h["MJD-OBS"] - float(row["mjd"])) < 1.0e-5
    if "ARCFILE" in h:
        assert row["product"] in h["ARCFILE"]
    t = Time(h["MJD-OBS"] + h["EXPTIME"] / 172800.0, format="mjd", scale="utc")
    earth = get_body_barycentric("earth", t).xyz.to_value("au")
    stars, sky = sphere(4, t.tcb.jyear, earth)
    center = np.array([h["CRVAL1"], h["CRVAL2"]])
    u = tangent(sky, *center)
    if "CD1_1" in h:
        cd = np.array([[h["CD1_1"], h["CD1_2"]], [h["CD2_1"], h["CD2_2"]]])
    else:
        cd = np.diag([h["CDELT1"], h["CDELT2"]]) @ np.array(
            [[h["PC001001"], h["PC001002"]], [h["PC002001"], h["PC002002"]]]
        )
    cd = cd * 3.6e6
    est = np.linalg.solve(cd, u.T).T + np.array([h["CRPIX1"], h["CRPIX2"]]) - 1.0
    mask = np.array(
        [r["source_id"] not in (BA, BB) and float(r["phot_g_mean_mag"]) < 20.7 for r in stars]
    )
    off, count = translate(a.astype("f4"), est[mask])
    approx = est + off
    j = next(j for j, r in enumerate(stars) if r["source_id"] == BA)
    rough = approx[j]
    target = peak(a, rough, 18)
    obs = crop(a, target, OBJECT)
    ref = []
    stamps = []
    for k in np.flatnonzero(mask):
        pt = approx[k]
        if (
            np.any(pt < 52)
            or np.any(pt > np.array(a.shape[::-1]) - 52)
            or np.linalg.norm(pt - rough) < 50
        ):
            continue
        pix = peak(a, pt, 12)
        cut = crop(a, pix, FIELD)
        stamps.append(cut)
        ref.append(
            dict(
                key=row["key"],
                source_id=stars[k]["source_id"],
                x=int(pix[0]),
                y=int(pix[1]),
                approx_x=float(pt[0]),
                approx_y=float(pt[1]),
            )
        )
    meta = dict(
        key=row["key"],
        date=row["date"],
        product=row["product"],
        program=row["program"],
        sha256=sha(p),
        detector=h["ESO DET CHIP1 ID"],
        mjd=float(t.mjd),
        sec=float(h["EXPTIME"]),
        earth_x=earth[0],
        earth_y=earth[1],
        earth_z=earth[2],
        year=t.tcb.jyear,
        airmass=h.get("AIRMASS"),
        parang_start=h.get("ESO TEL PARANG START"),
        parang_end=h.get("ESO TEL PARANG END"),
        altitude=h.get("ESO TEL ALT"),
        seeing=row["seeing"],
        ladc=h.get("ESO TEL LADC TARGSEPPOS"),
        x=int(target[0]),
        y=int(target[1]),
        dx_header=float(off[0]),
        dy_header=float(off[1]),
        n_offset=count,
        center_x=float(rough[0]),
        center_y=float(rough[1]),
        n_ref=len(stamps),
        pix=np.sqrt(abs(np.linalg.det(cd))),
    )
    arr = np.array(stamps)
    assert (
        min(len(arr), count) > 6
        and np.all(arr == arr.astype("uint16"))
        and np.all(obs == obs.astype("uint16"))
    )
    return meta, ref, arr.astype("uint16"), obs.astype("uint16")


def prepare(final=False):
    CACHE.mkdir(exist_ok=True, parents=True)
    sources = [r for r in read("results/fors_inventory.csv") if r["selected"] == "True"]
    A, B, C, D = [], [], [], []
    for row in sources:
        k = row["key"]
        path = Path("scratch", k + ".fits")
        if not final and not path.is_file():
            continue
        dest = CACHE / (k + ".npz")
        tag = sha(path) + sha(__file__) + sha("raw/fors_field4.csv") + sha("scr_images.py")
        need = True
        if dest.exists():
            with np.load(dest) as z:
                need = str(z["tag"]) != tag
        if need:
            meta, ref, a, b = extract(row, path)
            print(k, len(ref), meta["x"], meta["y"], int(b.max()), flush=True)
            np.savez_compressed(dest, tag=tag, meta=json.dumps(meta), ref=json.dumps(ref), a=a, b=b)
        with np.load(dest) as z:
            A.append(json.loads(str(z["meta"])))
            B += json.loads(str(z["ref"]))
            C.append(z["a"])
            D.append(z["b"])
    root = Path("input") if final else Path("scratch")
    save(root / "fors_frames.csv", A)
    save(root / "fors_stars.csv", B)
    np.savez_compressed(root / "fors_windows.npz", stars=np.concatenate(C), target=np.stack(D))
    print("Science frames and reference stars", len(A), len(B))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--final", action="store_true")
    prepare(p.parse_args().final)
