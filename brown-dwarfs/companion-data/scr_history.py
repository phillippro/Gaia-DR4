"""Independent control reductions of early NACO epochs, including four SDI beams."""
import argparse
from collections import defaultdict
from itertools import groupby
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, median_filter

from inventory import read, save, sha
from scr_astro import epoch, process
from scr_images import clip, extract, plane_data
from scr_input import checks


def load_sdi(group):
    parts = []
    for row in group:
        p = Path("scratch", row["key"] + ".fits")
        h, a, _, n = plane_data(p)
        offset = [float(h["ESO SEQ CUMOFFSET" + s]) for s in ("X", "Y")]
        parts.append((row, h, (a - np.median(a)).astype("f4"), offset, sha(p)))
    sky = [a for _, _, a, v, _ in parts if np.linalg.norm(v) > 150]
    assert len(sky) >= 2
    bg = np.median(np.stack(sky), axis=0)
    data = []
    arrays = {}
    sky_files = []
    for item, h, a, v, digest in parts:
        if np.linalg.norm(v) > 150:
            sky_files.append(
                dict(key=item["key"], product=item["dp_id"], sha256=digest, mjd=h["MJD-OBS"])
            )
            continue
        sub = a - bg
        cleaned = gaussian_filter(median_filter(sub, 3), 1.5)
        angle = float(h["ESO ADA POSANG"])
        cd = 3.6e6 * np.array([[h["CD1_1"], h["CD1_2"]], [h["CD2_1"], h["CD2_2"]]])
        pix = abs(np.linalg.det(cd)) ** 0.5
        for j, (col, row) in enumerate([(0, 0), (512, 0), (0, 512), (512, 512)]):
            box = cleaned[row + 60 : row + 452, col + 60 : col + 452]
            y, x = np.unravel_index(box.argmax(), box.shape)
            x += col + 60
            y += row + 60
            k = item["key"] + "_q" + str(j)
            label = f"SDI{angle:.0f}_q{j}"
            arrays[k] = clip(sub, x, y, 110)
            data.append(
                dict(
                    key=k,
                    date=item["date"],
                    band=label,
                    instrument="NACO SDI",
                    program=item["prog_id"],
                    product=item["dp_id"],
                    sha256=digest,
                    exp_s=item["exposure"],
                    mjd=h["MJD-OBS"],
                    used=1,
                    cx=x,
                    cy=y,
                    posang=angle,
                    offx=v[0],
                    offy=v[1],
                    pix=pix,
                    ee=cd[0, 0],
                    en=cd[0, 1],
                    ne=cd[1, 0],
                    nn=cd[1, 1],
                )
            )
        print(item["key"], angle, cd[0], flush=True)
    save("input/scr_sdi_sky.csv", sky_files)
    return data, arrays


def prepare():
    rows = []
    cuts = {}
    for day, g in groupby(checks(), key=lambda r: r["date"]):
        group = list(g)
        print(day, len(group), flush=True)
        key = group[0]["key"].rsplit("_", 1)[0]
        if day == "2005-05-29":
            data, raw = load_sdi(group)
            rows.extend(data)
            cuts.update(raw)
        else:
            extract(group)
            root = Path("scratch", key + "_stamps")
            rows.extend(read(root.with_suffix(".csv")))
            with np.load(root.with_suffix(".npz")) as z:
                cuts.update({k: z[k] for k in z})
    save("input/scr_check_products.csv", rows)
    np.savez_compressed("input/scr_check_stamps.npz", **cuts)


def measure():
    groups = defaultdict(list)
    for a in read("input/scr_check_products.csv"):
        groups[a["date"], a["band"]].append(a)
    ref = read("input/scr_relative.csv")
    out = []
    qc = []
    all_sets = []
    with np.load("input/scr_check_stamps.npz") as data:
        for (day, band), group in sorted(groups.items()):
            tests, quality, _, _ = process(group, data)
            qc.extend(quality)
            all_sets.extend(tests)
            est = epoch(tests)
            prior = {"2005-05-01": ref[0], "2005-05-29": ref[1], "2006-05-03": ref[2]}[day]
            sep = est["sep"] - float(prior["sep_mas"])
            pa = (est["pa"] - float(prior["pa_deg"]) + 180.0) % 360.0 - 180.0
            print(day, band, round(sep, 2), round(pa, 3), est["reason"], flush=True)
            out.append(
                dict(
                    **{
                        k: est[k]
                        for k in (
                            "date",
                            "band",
                            "instrument",
                            "n",
                            "pix",
                            "mjd",
                            "sep",
                            "pa",
                            "snr",
                            "contrast",
                            "half_diff",
                            "median_diff",
                            "peak_diff",
                            "centroid_mas",
                            "passed",
                            "reason",
                            "east",
                            "north",
                            "dx",
                            "dy",
                            "ratio",
                        )
                    },
                    published_date=prior["date"],
                    diff_mas=sep,
                    diff_deg=pa,
                    adopt=False,
                )
            )
    save("results/scr_checks.csv", out)
    save("results/scr_check_quality.csv", qc)
    save("results/scr_check_sets.csv", all_sets)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    if ap.parse_args().prepare:
        prepare()
    else:
        measure()
