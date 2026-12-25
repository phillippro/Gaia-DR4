"""Check target attribution in CRIRES+ before using one-dimensional products.

Measure the cross-dispersion profiles on both beam positions independently.
The separation is allowed to move within a window set by Gaia and the slit.
A local amplitude is diagnostic, not calibrated photometry.
"""
import io
import json
import subprocess
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares

from inventory import read, save, sha

SETTINGS = {
    "J1228": ([321, 577, 820, 1051, 1271, 1482, 1684], -1),
    "Y1029": ([139, 386, 622, 848, 1065, 1273, 1473, 1666], -1),
    "K2148": ([224, 583, 907, 1207, 1484, 1741], 1),
}


def data(path):
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x9d":
        raw = subprocess.run(["gzip", "-dc"], input=raw, stdout=subprocess.PIPE, check=True).stdout
    with fits.open(io.BytesIO(raw)) as f:
        h = f[0].header
        return h, np.stack([f[j].data for j in (1, 2, 3)]).astype("f4")


def pair(a, b):
    ha, x = data(a)
    hb, y = data(b)
    assert ha["ESO INS WLEN ID"] == hb["ESO INS WLEN ID"]
    assert {ha["ESO SEQ NODPOS"], hb["ESO SEQ NODPOS"]} == {"A", "B"}
    if ha["ESO SEQ NODPOS"] == "A":
        return ha, hb, x - y
    return hb, ha, y - x


def moffat(t, w):
    return (1.0 + (t / w) ** 2 * (2.0 ** (1.0 / 2.5) - 1.0) * 4.0) ** -2.5


def fitprof(blob, rough, sgn, dist):
    # One side of the spectrum. Never include the other nod's faint trace.
    rng = (
        np.arange(-24, 25)
        if abs(dist) < 22
        else (np.arange(-45, 20) if dist < 0 else np.arange(-19, 46))
    )
    x = rng + rough
    if x[0] < 0 or x[-1] >= len(blob):
        return
    v = sgn * blob[x]
    bg = np.median(v)
    H = np.max(v[abs(rng) < 4]) - bg
    if H <= 0:
        return
    v = (v - bg) / H

    def model(q):
        p, w, b, f, g, r, k = q
        return b + r * rng + f * moffat(rng - p, w) + g * moffat(rng - p - dist - k, w)

    def resid(q):
        return model(q) - v

    sig = 0.03 if abs(dist) < 22 else 0.008
    bnds = ([-4.0, 2.0, -0.7, 0.2, -0.1, -0.03, -3.5], [4.0, 25.0, 0.6, 2.5, 1.5, 0.03, 3.5])
    r = least_squares(
        resid,
        [0.0, 7.0, -0.1, 1.0, 0.33 if abs(dist) < 22 else 0.02, 0.0, 0.0],
        bounds=bnds,
        loss="soft_l1",
        f_scale=sig,
    )
    p, w, b, f, g, u, k = r.x
    err = np.sqrt(np.mean(r.fun ** 2))
    return dict(
        center=rough + p,
        width=w,
        amplitude=H * f,
        background=sgn * (b * H + bg),
        ratio=g / f,
        distance=dist + k,
        fit_rms=err,
    )


def extracts():
    profiles = []
    meta = []
    for row in read("input/cr_pairs.csv"):
        key = row["key"]
        if key not in (
            "delorme_J1228_60548_263",
            "delorme_Y1029_60547_137",
            "sips_K2148_60169_093",
        ):
            continue
        p, q = [Path("scratch/rawpair_" + key + f"_{j}.fits") for j in (0, 1)]
        a, b, x = pair(p, q)
        for path in [p, q]:
            j = json.loads((Path("queries") / (path.stem + ".json")).read_text())
            meta.append(dict(key=key, dp_id=j["dp_id"], path=path.name, sha256=sha(path)))
        for c in [1, 2, 3]:
            y = np.nanmedian(x[c - 1, :, 960:1088], axis=1)
            profiles += [
                dict(key=key, chip=c, px=i, counts=v, throw=a["ESO SEQ NODTHROW"])
                for i, v in enumerate(y)
            ]
    save("input/slit_profiles.csv", profiles)
    save("input/slit_files.csv", meta)


def main():
    from queries import catalog

    cat = catalog()
    out = []
    rr = read("input/slit_profiles.csv")
    for row in read("input/cr_pairs.csv"):
        slices = [a for a in rr if a["key"] == row["key"]]
        if not slices:
            continue
        r, s = [cat[row[k]] for k in ["source1", "source2"]]
        dx = (float(r["ra"]) - float(s["ra"])) * np.cos(np.deg2rad(float(r["dec"])))
        sep = 3600 * np.hypot(dx, float(r["dec"]) - float(s["dec"]))
        centers, side = SETTINGS[row["setup"]]
        throw = float(slices[0]["throw"])
        along = side * np.sqrt(sep ** 2 - float(row["slit_offset_if_sky"]) ** 2)
        for j in [1, 2, 3]:
            blob = np.array([float(x["counts"]) for x in slices if int(x["chip"]) == j])
            for mid in centers:
                i = mid - 27 + np.argmax(blob[mid - 27 : mid + 28])
                k = i + int(round(throw / 0.056)) - 10
                l = k + np.argmin(blob[k : k + 21])
                scale = throw / (l - i)
                if not 0.049 < scale < 0.065:
                    continue
                for label, c, sgn in [("A", i, 1), ("B", l, -1)]:
                    fit = fitprof(blob, c, sgn, along / scale)
                    if not fit:
                        continue
                    out.append(
                        dict(
                            product=row["key"],
                            setup=row["setup"],
                            chip=j,
                            nod=label,
                            y_guess=mid,
                            scale_arcsec=scale,
                            sky_sep=sep,
                            projected=along,
                            expected_px=along / scale,
                            **fit,
                            arcsec=fit["distance"] * scale,
                        )
                    )
    save("results/slit_check.csv", out)
    for k in SETTINGS:
        rows = [u for u in out if u["setup"] == k]
        print(
            k,
            len(rows),
            *(
                np.round(np.median([r[q] for r in rows]), 4)
                for q in ("expected_px", "distance", "ratio", "fit_rms", "width", "arcsec")
            ),
        )


if __name__ == "__main__":
    import sys

    if "--extract" in sys.argv:
        extracts()
    main()
