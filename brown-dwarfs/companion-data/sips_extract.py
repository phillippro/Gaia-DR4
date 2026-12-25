"""Measure two traces independently in CRIRES+ K2148 nod pairs, if resolved.

This is a detector-level cross-check and does not replace the instrument
pipeline. Wavelengths are initialized from the corresponding IDP. Nodding,
centering, saturation, detector defects and slit averaging are tested later.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

from inventory import read, save, sha
from slitcheck import SETTINGS, fitprof, moffat, pair


def centers(blob, center, throw):
    # Find matching positive and negative beams, accounting for distance
    # between the upper orders and for the setup-dependent nod throw.
    x = np.arange(max(22, center - 92), min(len(blob) - 40 - int(throw / 0.055), center + 93))
    if len(x) == 0:
        return
    k = np.arange(-10, 11) + round(throw / 0.0563)
    corr = blob[x, None] - blob[x[:, None] + k[None, :]]
    i, j = np.unravel_index(np.argmax(corr), corr.shape)
    if abs(x[i] - center) > 80:
        return
    return x[i], x[i] + k[j]


def optimal(image, center, separation, width, component, mode):
    # Column-wise solution of two stellar profiles + a background. Estimate
    # noise from the residual distribution, and downweight deviant pixels.
    pix = np.arange(image.shape[1])
    ix = np.rint(center).astype(int)[None, :] + np.arange(-20, 35)[:, None]
    if ix.min() < 0 or ix.max() >= image.shape[0]:
        return
    Z = image[ix, pix]
    tx = ix - center
    a = moffat(tx, width)
    b = moffat(tx - separation, width)
    if mode == "narrow":
        a = moffat(tx, width * 0.83)
        b = moffat(tx - separation, width * 0.83)
    if mode == "single":
        b = b * 0.0
    D = np.stack([a, b, np.ones_like(a), tx / 25.0], axis=-1).transpose(1, 0, 2).astype(float)
    n = np.ones_like(Z)
    n[:, ~np.isfinite(Z).all(axis=0)] = 0.0
    Z = np.nan_to_num(Z).astype(float).T
    W = n.T
    for it in range(4):
        H = D.transpose(0, 2, 1) * W[:, None, :]
        cov = np.linalg.inv(H @ D + 1.0e-7 * np.eye(4)[None, :, :])
        fit = (cov @ (H @ Z[:, :, None]))[:, :, 0]
        res = Z - (D @ fit[:, :, None])[:, :, 0]
        scatter = 1.4826 * np.median(abs(res), axis=1)
        noise = np.maximum(1.0, median_filter(scatter, size=17))[:, None]
        W = n.T / (1.0 + (res / (5.0 * noise)) ** 4)
    err = np.sqrt(np.abs(cov[:, component, component])) * np.maximum(noise[:, 0], scatter)
    core = abs(tx - separation * component) < 2.0
    bad = np.any((W.T < 0.06) & core, axis=0) | (W.sum(axis=1) < 35.0)
    flux = fit[:, component]
    # Independent narrow-aperture check with explicit subtraction of neighbour wings.
    if mode == "aperture":
        ii = abs(tx - separation * component) < 3.2
        v = D[:, :, component]
        wt = ii.T * W
        flux = np.sum((res + fit[:, component, None] * v) * wt, axis=1) / np.maximum(
            (v * wt).sum(axis=1), 0.1
        )
    ok = (~bad) & np.isfinite(flux)
    return np.stack([flux, err, ok.astype(float)])


def trace(x, det, order, labels, throw, projected, sky):
    # Use barycentric sign only in the velocity step. Here x remains in detector order.
    center = SETTINGS["K2148"][0][order - 2]
    prof = np.stack(
        [np.nanmedian(v, axis=1) for v in np.split(x, 12 if x.shape[-1] % 12 == 0 else 16, axis=1)]
    )
    # Median of the inner bins identifies the two beams, then refit their
    # displacement independently along each detector.
    central = np.nanmedian(prof[3:-3], axis=0)
    rough = centers(central, center, throw)
    if rough is None:
        return
    left, right = rough
    scale = throw / (right - left)
    dist = projected / scale
    for label, rough, sgn in [("A", left, 1), ("B", right, -1)]:
        line = []
        for j, v in enumerate(prof):
            i = rough - 6 + np.argmax(sgn * v[rough - 6 : rough + 7])
            f = fitprof(v, i, sgn, dist)
            if f is not None and f["fit_rms"] < 0.24 and abs(f["center"] - rough) < 8:
                line.append(
                    [
                        (j + 0.5) / len(prof) * 2 - 1.0,
                        f["center"],
                        f["width"],
                        f["distance"],
                        f["ratio"],
                        f["fit_rms"],
                        f["amplitude"],
                    ]
                )
        if len(line) < 9:
            continue
        line = np.array(line)
        for _ in range(3):
            t, y = line[:, :2].T
            pol = np.polyfit(t, y, 2)
            z = y - np.polyval(pol, t)
            sel = abs(z) < max(0.5, 4.0 * 1.4826 * np.median(abs(z - np.median(z))))
            if sel.all() or sel.sum() < 8:
                break
            line = line[sel]
        xx = np.linspace(-1.0, 1.0, 2048)
        center_y = np.polyval(pol, xx)
        w, d, r, err, h = np.median(line[:, 2:], axis=0)
        # "ELEV" pointings have no fixed sky orientation. Fit their brightest
        # beam as a control, without calling the second profile a detection.
        resolved = (
            sky
            and 2.1 < w < 1.05 * abs(dist)
            and 0.07 < r < 1.5
            and abs(d - dist) < 2.7
            and np.std(z) < 1.3
        )
        for k in range(2 if resolved else 1):
            modes = ["main", "aperture", "narrow"] if resolved else ["single"]
            amps = [optimal(sgn * x, center_y, d, w, k, mode) for mode in modes]
            if any(a is None for a in amps):
                continue
            if len(amps) == 1:
                amps *= 3
            meta = dict(
                **labels,
                nod=label,
                order=order,
                chip=det,
                profile="secondary" if k else "primary",
                scale=scale,
                dist_hint=dist,
                dist_fit=d,
                sep_mas=d * scale * 1000,
                ratio=r,
                positive_amplitude=h,
                fwhm=w,
                center=np.median(center_y),
                fit_rms=err,
                trace_scatter=np.std(z),
                bins=len(line),
                geometric=sky,
                resolved=resolved
            )
            yield meta, np.stack(amps)


def getpairs(partial):
    for r in read("input/cr_pairs.csv"):
        if r["system"] != "sips":
            continue
        paths = sorted(Path("scratch").glob("rawpair_" + r["key"] + "_*.fits"))
        if not partial:
            assert len(paths) == int(r["nraw"])
        files = []
        for p in paths:
            meta = Path("scratch/sips_cache") / (p.stem + ".json")
            if not meta.exists():
                # Inspect the header of the compressed file and cache the nod labels.
                from slitcheck import data

                h, x = data(p)
                m = json.loads(Path("queries", p.stem + ".json").read_text())
                ent = dict(
                    file=p.name,
                    dp_id=m["dp_id"],
                    key=r["key"],
                    sha256=sha(p),
                    nod=h["ESO SEQ NODPOS"],
                    mjd=h["MJD-OBS"],
                    throw=h["ESO SEQ NODTHROW"],
                )
                meta.write_text(json.dumps(ent))
                del x
            files.append(json.loads(meta.read_text()))
        files.sort(key=lambda a: a["mjd"])
        for k in range(0, len(files) - 1, 2):
            u, v = files[k : k + 2]
            if u["nod"] == v["nod"]:
                if partial:
                    continue
                raise ValueError((u, v))
            yield r, u, v, k // 2


def main(partial=False):
    folder = Path("scratch/sips_cache")
    folder.mkdir(exist_ok=True)
    rows = []
    data = []
    files = []
    for r, a, b, i in getpairs(partial):
        files += [a, b]
        dest = folder / (r["key"] + "_" + str(i) + ".npz")
        if not dest.exists():
            h, k, x = pair(Path("scratch", a["file"]), Path("scratch", b["file"]))
            assert r["setup"] == "K2148"
            labels = dict(key=r["key"], date=r["date"], pair=i, first=a["dp_id"], second=b["dp_id"])
            proj = (0.79178 ** 2 - float(r["slit_offset_if_sky"] or 0) ** 2) ** 0.5
            out = []
            for det in range(1, 4):
                for order in range(2, 8):
                    out.extend(
                        trace(x[det - 1], det, order, labels, a["throw"], proj, r["mode"] == "SKY")
                    )
            if not out:
                raise ValueError("No profiles in " + r["key"])
            indices, values = zip(*out)
            np.savez(
                dest, meta=json.dumps(indices, default=float), spec=np.stack(values).astype("f4")
            )
        with np.load(dest) as d:
            q = json.loads(str(d["meta"]))
            assert (
                q[0]["first"] == a["dp_id"] and q[0]["second"] == b["dp_id"]
            ), "Remove stale pair cache " + str(dest)
            rows += q
            data.append(d["spec"])
        print(
            r["key"],
            i,
            len(q),
            sum(z["profile"] == "secondary" for z in q),
            *[
                np.round(np.median([z[k] for z in q]), 3)
                for k in ("ratio", "dist_fit", "fwhm", "fit_rms")
            ],
            flush=True
        )
    root = Path("scratch" if partial else "input")
    save(root / "sips_files.csv", files)
    save(root / "sips_raw.csv", rows)
    np.savez_compressed(root / "sips_raw.npz", spec=np.concatenate(data))


if __name__ == "__main__":
    main("--partial" in sys.argv)
