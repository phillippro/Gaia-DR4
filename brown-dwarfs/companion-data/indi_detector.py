"""Prepare small detector windows for an independent NACO measurement of Ba and Bb.

The compact replay starts from the windows, including unsuccessful detections.
A day is a calibration control if its date is listed in Chen et al. Table 1.
Use broad separation ranges, without a predicted phase, for the target.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter, median_filter

from indi_extra_input import frames, standards
from inventory import save, sha
from scr_images import clip, plane_data

R = 18
CACHE = Path("scratch/ibdetector")


def peaks(a, h, cal):
    cd = 3.6e6 * np.array([[h["CD1_1"], h["CD1_2"]], [h["CD2_1"], h["CD2_2"]]])
    pix = abs(np.linalg.det(cd)) ** 0.5
    # Reject isolated bad pixels. A broad background estimate removes ghosts and gradients.
    small = a[::5, ::5].astype(float)
    rms = max(0.5, 1.4826 * np.median(abs(small - np.median(small))))
    clean = median_filter(a, size=3)
    u = gaussian_filter(clean, 1.45) - gaussian_filter(clean, 7.5)
    noise = max(0.1, 1.4826 * np.median(abs(u[::5, ::5] - np.median(u[::5, ::5]))))
    edge = R + 2
    u[:edge] = u[-edge:] = u[:, :edge] = u[:, -edge:] = -1.0e9
    y, x = np.nonzero((u == maximum_filter(u, size=11)) & (u > 3.0 * noise))
    ix = np.argsort(-u[y, x], kind="stable")[:40]
    x, y = x[ix], y[ix]
    z = u[y, x]
    ranked = []
    for i in range(min(len(x), 8)):
        for k in range(i + 1, len(x)):
            e, n = cd @ np.array([x[k] - x[i], y[k] - y[i]])
            sep = np.hypot(e, n)
            pa = np.rad2deg(np.arctan2(e, n)) % 360.0
            if cal:
                if abs(sep - 8906.0) > 300.0 or abs((pa - 348.0 + 90.0) % 180.0 - 90.0) > 3.0:
                    continue
            elif not 94.0 < sep < 1250.0:
                continue
            ratio = z[k] / z[i]
            val = z[k] * np.sqrt(1.0 / max(ratio, 0.09))
            ranked.append((val, i, k, sep, pa))
    ranked.sort(reverse=True)
    if ranked:
        _, i, j, sep, pa = ranked[0]
        if cal and pa < 260.0:
            i, j = j, i
            pa = (pa + 180.0) % 360.0
        contrast = ranked[0][0] / ranked[1][0] if len(ranked) > 1 else 99.0
    else:
        i = j = 0
        sep = pa = contrast = 0.0
    if len(z):
        p = np.array([[x[i], y[i]], [x[j], y[j]]], dtype=int)
        ratio = z[j] / z[i]
        sn1 = z[i] / noise
        sn2 = z[j] / noise
    else:
        p = np.tile(np.array(a.shape, dtype=int)[::-1] // 2, (2, 1))
        ratio = sn1 = sn2 = 0.0
    cuts = np.array([clip(a, xx, yy, R) for xx, yy in p], dtype=np.float32)
    assert cuts.shape == (2, 2 * R + 1, 2 * R + 1)
    info = dict(
        x1=p[0, 0],
        y1=p[0, 1],
        x2=p[1, 0],
        y2=p[1, 1],
        peak1=float(sn1),
        peak2=float(sn2),
        ratio=float(ratio),
        noise_pix=float(rms),
        noise_map=float(noise),
        contrast=float(contrast),
        pairs=len(ranked),
        pix=pix,
        rough_mas=sep,
        rough_pa=pa,
        ee=cd[0, 0],
        en=cd[0, 1],
        ne=cd[1, 0],
        nn=cd[1, 1],
    )
    return info, cuts


def reduce_group(entries, cal=False):
    files = [Path("scratch", r["key"] + ".fits") for r in entries]
    root = CACHE / files[0].stem.rsplit("_", 1)[0]
    hashes = [sha(f) for f in files]
    fingerprint = [sha(__file__), sha("scr_images.py")] + hashes
    if root.with_suffix(".npz").is_file() and root.with_suffix(".json").is_file():
        cached = json.loads(root.with_suffix(".json").read_text())
        if cached["signature"] == fingerprint:
            return root
    props = []
    stack = []
    for p, r in zip(files, entries):
        h, a, _, n = plane_data(p)
        assert n == 1 and h["INSTRUME"].strip() == "NAOS+CONICA"
        assert abs(float(r["mjd_obs"]) - h["MJD-OBS"]) < 1.0e-5
        if "ARCFILE" in h:
            assert r["dp_id"] in h["ARCFILE"]
        props.append(h)
        stack.append(np.nan_to_num(a - np.nanmedian(a)).astype("f4"))
    stack = np.stack(stack)
    sky = np.median(stack, axis=0)
    index = []
    windows = []
    for j, (r, a, h) in enumerate(zip(entries, stack, props)):
        # With two frames the median subtraction is half their difference.
        m, stamp = peaks(a - sky if len(stack) > 1 else a, h, cal)
        index.append(
            dict(
                key=r["key"],
                date=r["date"],
                band=r["band"],
                control=r["control"],
                standard=cal,
                product=r["dp_id"],
                program=r["prog_id"],
                ob=r["ob_id"],
                sha256=hashes[j],
                mjd=h["MJD-OBS"],
                seconds=h["EXPTIME"],
                dit=h["ESO DET DIT"],
                ndit=h["ESO DET NDIT"],
                camera=h.get("ESO INS OPTI7 NAME", ""),
                offset_x=h.get("ESO SEQ CUMOFFSETX", 0.0),
                offset_y=h.get("ESO SEQ CUMOFFSETY", 0.0),
                alt=h.get("ESO TEL ALT"),
                start_pa=h.get("ESO TEL PARANG START"),
                end_pa=h.get("ESO TEL PARANG END"),
                airmass=h.get("AIRMASS"),
                pressure=h.get("ESO TEL AMBI PRES START"),
                temperature=h.get("ESO TEL AMBI TEMP"),
                seeing=h.get("ESO TEL AMBI FWHM START"),
                **m
            )
        )
        windows.append(stamp)
    np.savez_compressed(root.with_suffix(".npz"), cuts=np.stack(windows))
    root.with_suffix(".json").write_text(
        json.dumps(dict(signature=fingerprint, entries=index), indent=2, default=float)
    )
    print(
        root.name,
        len(entries),
        sum(r["pairs"] > 0 for r in index),
        np.round([r["rough_mas"] for r in index], 1),
        flush=True,
    )
    return root


def groups(cal):
    blocks = defaultdict(list)
    for r in standards() if cal else frames():
        if Path("queries", r["key"] + ".json").exists():
            blocks[r["date"], r["band"]].append(r)
    return blocks


def run(final=False):
    CACHE.mkdir(parents=True, exist_ok=True)
    for cal in [False, True]:
        rows = []
        windows = []
        for key, entries in groups(cal).items():
            if not all(Path("scratch", r["key"] + ".fits").is_file() for r in entries):
                if final:
                    raise FileNotFoundError(key)
                continue
            p = reduce_group(entries, cal)
            with np.load(p.with_suffix(".npz")) as a:
                windows.append(a["cuts"])
            rows.extend(json.loads(p.with_suffix(".json").read_text())["entries"])
        if rows:
            dest = Path("input" if final else "scratch") / (
                "indi_calibrator" if cal else "indi_detector"
            )
            save(dest.with_suffix(".csv"), rows)
            np.savez_compressed(dest.with_suffix(".npz"), windows=np.concatenate(windows))
            print(dest, len(rows), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--final", action="store_true")
    run(ap.parse_args().final)
