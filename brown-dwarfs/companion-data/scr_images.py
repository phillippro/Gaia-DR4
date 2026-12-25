"""Build compact image stamps for SCR J1845 without an orbit prediction.

The large optional detector products are streamed one plane at a time.
All supplied stamps can be measured from the released compact inputs.
"""
import argparse
import subprocess
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, maximum_filter, median_filter

from inventory import read, save, sha
from scr_input import options


def plane_data(path):
    with path.open("rb") as f:
        raw = f.read(6) == b"SIMPLE"
    command = ["cat", str(path)] if raw else ["gzip", "-dc", str(path)]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as p:
        stream = p.stdout
        header = b""
        while True:
            piece = stream.read(2880)
            if not piece:
                raise ValueError(path)
            header += piece
            if any(piece[i : i + 8] == b"END     " for i in range(0, 2880, 80)):
                break
        h = fits.Header.fromstring(header)
        ny, nx = h["NAXIS2"], h["NAXIS1"]
        dt = np.dtype({16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[h["BITPIX"]])
        size = ny * nx * dt.itemsize
        planes = h.get("NAXIS3", 1)
        use = planes
        if h["INSTRUME"].strip() == "NAOS+CONICA" and planes > 1:
            if planes == h.get("ESO DET NDIT", 0) + 1:
                use -= 1
        sums = np.zeros((2, ny, nx), float)
        counts = [0, 0]
        for i in range(planes):
            a = np.frombuffer(stream.read(size), dtype=dt).reshape(ny, nx)
            if i < use:
                sums[i % 2] += a
                counts[i % 2] += 1
        while stream.read(2 ** 20):
            pass
        if p.wait() != 0:
            raise ValueError(path)
    result = (sums[0] + sums[1]) / use
    scl = h.get("BSCALE", 1.0)
    zero = h.get("BZERO", 0.0)
    result = result * scl + zero
    diff = (sums[0] / counts[0] - sums[1] / counts[1]) * scl if counts[1] else None
    return h, result, diff, use


def frame(path, data=None):
    h, a, diff, use = plane_data(path) if data is None else data
    a = np.nan_to_num(a, nan=np.nanmedian(a))
    cd = np.array([[h["CD1_1"], h["CD1_2"]], [h["CD2_1"], h["CD2_2"]]]) * 3.6e6
    scale = abs(np.linalg.det(cd)) ** 0.5
    stats = np.percentile(a[20:-20, 20:-20], [10, 50, 90])
    # Suppress hot pixels and reject the amplifier edges. Search the full
    # annulus without selecting an orbital position angle.
    smooth = median_filter(a, size=3)
    s = gaussian_filter(smooth, 1.5) - gaussian_filter(smooth, 9.0)
    k = 76
    s[:k, :] = s[-k:, :] = s[:, :k] = s[:, -k:] = 0.0
    mask = (s == maximum_filter(s, size=17)) & (s > 0)
    y, x = np.nonzero(mask)
    ids = np.argsort(-s[y, x])[:400]
    pts = []
    for i in ids:
        u, v = x[i], y[i]
        if any((p[0] - u) ** 2 + (p[1] - v) ** 2 < 20 ** 2 for p in pts):
            continue
        pts.append((u, v, s[v, u]))
        if len(pts) == 30:
            break
    ax, ay, val = pts[0]
    peaks = []
    for cx, cy, height in pts:
        dx, dy = cx - ax, cy - ay
        e, n = cd @ np.array([dx, dy])
        r = np.hypot(e, n)
        pa = np.rad2deg(np.arctan2(e, n)) % 360.0
        peaks.append(
            dict(
                x=cx, y=cy, score=height, rel=height / val, sep=r, pa=pa, in_annulus=415 < r < 3800
            )
        )
    row = dict(
        key=path.stem,
        instrument=h["INSTRUME"],
        band=path.stem.split("_")[-2],
        mjd=h["MJD-OBS"],
        planes=h.get("NAXIS3", 1),
        ndit=h.get("ESO DET NDIT"),
        used=use,
        dit=h.get("ESO DET DIT", h.get("ESO DET SEQ1 DIT")),
        nx=a.shape[1],
        ny=a.shape[0],
        pix=scale,
        ee=cd[0, 0],
        en=cd[0, 1],
        ne=cd[1, 0],
        nn=cd[1, 1],
        posang=h.get("ESO ADA POSANG"),
        middle=stats[1],
        spread=(stats[2] - stats[0]) / 2.563,
        maximum=float(a.max()),
    )
    return row, peaks, a, diff, h


def pilot(files):
    for p in files:
        row, peaks, a, diff, h = frame(p)
        print(
            p.stem,
            *[
                f"{k}={row[k]}"
                for k in ("planes", "ndit", "used", "pix", "posang", "middle", "spread", "maximum")
            ],
        )
        print(
            [
                (q["x"], q["y"], round(q["score"], 1), round(q["sep"]), round(q["pa"], 2))
                for q in peaks[:7]
            ]
        )
        root = Path("scratch") / (p.stem + ".head")
        root.write_text(h.tostring(sep="\n", padding=False))
        # Downsample only the pilot for visual checking of the identification.
        np.savez_compressed(Path("scratch") / (p.stem + "_pilot.npz"), a=a[::2, ::2].astype("f4"))


def clip(a, cx, cy, m):
    result = np.full((2 * m + 1, 2 * m + 1), np.nan, dtype="f4")
    y, x = max(0, cy - m), max(0, cx - m)
    b = a[y : cy + m + 1, x : cx + m + 1]
    j, k = y - cy + m, x - cx + m
    result[j : j + b.shape[0], k : k + b.shape[1]] = b
    return result


def extract(entries):
    paths = [Path("scratch", r["key"] + ".fits") for r in entries]
    assert len({a["date"] for a in entries}) == 1
    key = entries[0]["key"].rsplit("_", 1)[0]
    out = Path("scratch", key + "_stamps.npz")
    if out.exists() and [p.stem for p in paths] == [
        a["key"] for a in read(out.with_suffix(".csv"))
    ]:
        return
    use_sky = len(entries) > 1 and entries[0]["instrument"] != "ERIS"
    if use_sky:
        # Store floats to bound memory, then use the jitter pattern as sky.
        data = []
        for p in paths:
            h, a, _, n = plane_data(p)
            a = np.nan_to_num(a - np.nanmedian(a))
            data.append((h, a.astype("f4"), None, n))
        sky = np.median(np.stack([f[1] for f in data]), axis=0)
    rows = []
    cuts = {}
    for j, (p, r) in enumerate(zip(paths, entries)):
        if use_sky:
            h, a, _, n = data[j]
            cleaned = (h, a - sky, None, n)
        else:
            cleaned = plane_data(p)
        info, peaks, a, diff, h = frame(p, data=cleaned)
        best = peaks[0]
        cx, cy = best["x"], best["y"]
        m = 180 if use_sky else 320
        cut = clip(a, cx, cy, m)
        cuts[p.stem] = cut
        if not use_sky and diff is not None:
            cuts[p.stem + "_diff"] = clip(diff, cx, cy, m)
        rows.append(
            dict(
                **info,
                date=r["date"],
                product=r["dp_id"],
                program=r["prog_id"],
                exp_s=r["exposure"],
                fwhm=r["tel_ambi_fwhm_start"],
                cx=cx,
                cy=cy,
                peak=best["score"],
                sky=use_sky,
                offx=h.get("ESO SEQ CUMOFFSETX"),
                offy=h.get("ESO SEQ CUMOFFSETY"),
                aos_rot=h.get("ESO AOS INS CON POSANG"),
                sha256=sha(p),
            )
        )
        print(p.stem, cx, cy, round(best["score"], 1), len(cuts), flush=True)
    np.savez_compressed(out, **cuts)
    save(out.with_suffix(".csv"), rows)


def prepare_all(final):
    entries = options()
    groups = {}
    for a in entries:
        if not Path("queries", a["key"] + ".json").is_file():
            continue
        groups.setdefault((a["date"], a["filter_path"]), []).append(a)
    rows = []
    stamps = {}
    for label, g in groups.items():
        if not all(Path("scratch", r["key"] + ".fits").exists() for r in g):
            if final:
                raise ValueError("Missing data " + str(label))
            continue
        key = g[0]["key"].rsplit("_", 1)[0]
        if g[0]["instrument"] == "ERIS":
            from scr_eris import prepare

            prepare(g)
            key += "_pair"
        else:
            extract(g)
        if final:
            out = Path("scratch", key + "_stamps.npz")
            rows.extend(read(out.with_suffix(".csv")))
            with np.load(out) as z:
                stamps.update({a: z[a] for a in z})
    if final:
        save("input/scr_products.csv", rows)
        np.savez_compressed("input/scr_stamps.npz", **stamps)
        print("Total", len(rows), "products")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", nargs="+")
    p.add_argument("--final", action="store_true")
    args = p.parse_args()
    if args.pilot:
        pilot([Path(x) for x in args.pilot])
    else:
        prepare_all(args.final)
