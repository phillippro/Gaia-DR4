"""Prepare two oppositely nodded ERIS NIX cubes for the SCR J1845 check."""
from pathlib import Path

import numpy as np
from astropy.io import fits

from inventory import save, sha
from scr_images import clip, frame, plane_data
from scr_input import options


def cache(p):
    root = p.with_suffix(".mean.npy")
    second = p.with_suffix(".split.npy")
    meta = p.with_suffix(".mean.hdr")
    if not all(k.exists() for k in (root, second, meta)):
        h, a, d, n = plane_data(p)
        assert n == 50
        np.save(root, a.astype("f4"))
        np.save(second, d.astype("f4"))
        meta.write_text(h.tostring())
    return fits.Header.fromstring(meta.read_text()), np.load(root), np.load(second)


def clean(a):
    a = a.copy()
    # Subtract readout offsets by detector row within each 64 column strip.
    v = a.reshape(len(a), -1, 64)
    v -= np.median(v, axis=2)[:, :, None]
    a -= np.median(a, axis=0)
    return a


def prepare(entries):
    assert len(entries) == 2
    paths = [Path("scratch", r["key"] + ".fits") for r in entries]
    key = "scr_20230609_J_pair"
    root = Path("scratch", key + "_stamps.npz")
    if root.exists() and root.with_suffix(".csv").exists():
        return
    header, a, s = cache(paths[0])
    print("First cube ready", flush=True)
    other, b, q = cache(paths[1])
    print("Second cube ready", flush=True)
    data = clean(a - b)
    split = clean(s - q)
    rows = []
    stamps = {}
    for i, (p, h, r) in enumerate(zip(paths, [header, other], entries)):
        sign = (-1) ** i
        record, peaks, _, _, _ = frame(p, (h, sign * data, None, 50))
        print(
            p.stem,
            [
                (z["x"], z["y"], round(z["score"]), round(z["sep"]), round(z["pa"], 1))
                for z in peaks[:10]
            ],
            flush=True,
        )
        x, y = peaks[0]["x"], peaks[0]["y"]
        stamps[p.stem] = clip(sign * data, x, y, 320)
        stamps[p.stem + "_diff"] = clip(sign * split, x, y, 320)
        rows.append(
            dict(
                **record,
                date=r["date"],
                product=r["dp_id"],
                program=r["prog_id"],
                exp_s=r["exposure"],
                fwhm=r["tel_ambi_fwhm_start"],
                cx=x,
                cy=y,
                peak=peaks[0]["score"],
                sky=True,
                offx=h.get("ESO OCS CUMOFFS RA"),
                offy=h.get("ESO OCS CUMOFFS DEC"),
                sha256=sha(p)
            )
        )
    np.savez_compressed(root, **stamps)
    save(root.with_suffix(".csv"), rows)
    print(
        "Primary dither", rows[0]["cx"] - rows[1]["cx"], rows[0]["cy"] - rows[1]["cy"], flush=True
    )


if __name__ == "__main__":
    prepare(
        [
            r
            for r in options()
            if r["instrument"] == "ERIS" and Path("queries", r["key"] + ".json").is_file()
        ]
    )
