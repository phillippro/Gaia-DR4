"""Offline Gaia DR4 target intake and per-CCD binary geometry for HD 41004.

Use the pilot's window cuts and time convention without importing any of the
original scripts, which execute on import. No fit or mass estimate is made.
"""
import argparse
from collections import Counter
import csv
from pathlib import Path

import numpy as np

import binary as b
import forecast
import hgca

PILOT = dict(image_rows=87, matched_transits=86, used_windows=371, used_transits=42, groups=27)
AF_COLUMNS = (
    "n_samp_al",
    "n_samp_ac",
    "scan_pos_angle",
    "sample_size_al",
    "sample_pos_al",
    "shear_term_al",
    "gates",
)
AST_COLUMNS = ("obs_time_tcb", "used_by_agis_al", "centroid_pos_al", "colour_factor_al")


def read_csv(path, required):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        need = set(required) | {"source_id", "transit_id"}
        if (
            not reader.fieldnames
            or need - set(reader.fieldnames)
            or len(set(reader.fieldnames)) != len(reader.fieldnames)
        ):
            raise ValueError(f"Check columns in {path.name}, need {sorted(need)}")
        data = {}
        for row in reader:
            tid = row["transit_id"].strip()
            if row["source_id"].strip() != str(hgca.GAIA) or not tid.isdecimal():
                raise ValueError(f"Check exact source and transit IDs in {path.name}")
            if tid in data:
                raise ValueError(
                    f"Duplicate transit {tid} in {path.name}. Resolve before matching."
                )
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"Malformed CSV row in {path.name}")
            data[tid] = row
    return data


def tokens(value):
    s = value.strip()
    if s[:1] in ("(", "[", "{"):
        if s[-1] != {"(": ")", "[": "]", "{": "}"}[s[0]]:
            raise ValueError("Malformed array")
        s = s[1:-1]
    return [z.strip() for z in s.split(",")]


def numeric(v):
    return float(v) if v.lower() not in ("", "null", "nan") else np.nan


def decode(row, keys):
    a = {}
    for key in keys:
        values = tokens(row[key])
        if len(values) != 10:
            raise ValueError(f"Expected ten CCD values in {key}")
        if key == "used_by_agis_al":
            values = [v.lower() for v in values]
            if set(values) - {"true", "false", "null", "", "1", "0"}:
                raise ValueError("Unrecognized AGIS mask")
            a[key] = np.array([v in ("true", "1") for v in values])
        else:
            a[key] = np.array([numeric(v) for v in values])
    return a


def select(images, astro):
    missed = Counter()
    kept = []
    for tid, im in images.items():
        if tid not in astro:
            missed["no_astrometry"] += 1
            continue
        a = astro[tid]
        if im["g_class"].strip() != "0":
            missed["other_class"] += 1
            continue
        corr = numeric(a["obs_time_bary_corr"].strip())
        pf = numeric(a["parallax_factor_al"].strip())
        if not np.isfinite([corr, pf]).all():
            missed["no_time_or_parallax"] += 1
            continue
        tab = {**decode(im, AF_COLUMNS), **decode(a, AST_COLUMNS)}
        samples = np.array([numeric(v) for v in tokens(im["af19_samples"])])
        ccd_row = int(im["ccd_row"])
        if not 1 <= ccd_row <= 7:
            raise ValueError("Expected CCD row in 1 through 7")
        # AF1 contains 18 x 6. The rest contain 18 x 12. Row 4 lacks AF9.
        last = 8 if ccd_row == 4 else 9
        # ESA CSV exports may retain an empty AF9 slot on row 4. Validate
        # its geometry and padding before accepting a fixed-length record.
        if ccd_row == 4 and samples.size == 1836:
            if (
                tab["n_samp_al"][9] != 0
                or tab["n_samp_ac"][9] != 0
                or not np.isnan(samples[1620:]).all()
            ):
                raise ValueError(f"Unexpected AF9 data on detector row 4 at transit {tid}")
            samples = samples[:1620]
        if samples.size != 108 + 216 * (last - 1):
            raise ValueError(f"Unexpected flattened AF size at transit {tid}")
        for j in range(1, last + 1):
            m = 6 if j == 1 else 12
            if tab["n_samp_al"][j] != 18 or tab["n_samp_ac"][j] != m:
                missed["ccd_geometry"] += 1
                continue
            start = 0 if j == 1 else 108 + 216 * (j - 2)
            z = samples[start : start + 18 * m].reshape(18, m)
            if not np.isfinite(z).all() or z.sum() <= 10000:
                missed["ccd_samples"] += 1
                continue
            t = (tab["obs_time_tcb"][j] + corr) / 3.15576e16 - 7.5
            h = np.deg2rad(tab["scan_pos_angle"][j])
            w = tab["sample_size_al"][j]
            x0 = tab["sample_pos_al"][j] + (m - 1) * tab["shear_term_al"][j] / 2
            if not np.isfinite([t, h, w, x0]).all() or not 57 < w < 61:
                missed["ccd_metadata"] += 1
                continue
            if not -3.5 < t < 3.5:
                raise ValueError("Check nanosecond TCB times relative to J2010")
            east, north = np.sin(h), np.cos(h)
            v = ((-42.74 * east + 65.188 * north) * t + 25.17 * pf - x0) / w
            if not 4 < v < 13 or abs(z.sum(axis=1).argmax() - v) >= 1.5:
                missed["ccd_centre"] += 1
                continue
            if not tab["used_by_agis_al"][j]:
                missed["ccd_not_used"] += 1
                continue
            if not np.isfinite(
                [tab[key][j] for key in ("centroid_pos_al", "colour_factor_al", "gates")]
            ).all():
                raise ValueError("Missing metadata for a selected CCD")
            kept.append(
                dict(
                    transit_id=tid,
                    ccd_row=ccd_row,
                    af=j,
                    gate=int(tab["gates"][j]),
                    bjd_tcb=b.EPOCH + t * b.YEAR,
                    angle_rad=h,
                    scale_al_mas=w,
                    pilot_al_mas=(104.382 + 3.575 * t) * east + (-252.513 + 12.179 * t) * north,
                )
            )
    if not kept:
        raise ValueError("No usable target CCDs in matched files")
    kept.sort(key=lambda r: (r["bjd_tcb"], r["transit_id"], r["af"]))
    grouped = {}
    for r in kept:
        grouped.setdefault(r["transit_id"], []).append(r["bjd_tcb"])
    mids = sorted((np.median(times), key) for key, times in grouped.items())
    blocks = np.cumsum(np.r_[True, np.diff([t for t, key in mids]) > 4.0])
    block = {key: int(k) for (t, key), k in zip(mids, blocks)}
    for r in kept:
        r["time_group"] = block[r["transit_id"]]
    counts = dict(
        image_rows=len(images),
        astrometry_rows=len(astro),
        matched_transits=len(set(images) & set(astro)),
        used_windows=len(kept),
        used_transits=len(grouped),
        groups=int(blocks[-1]),
    )
    return kept, counts, dict(missed)


def predict(kept, solutions):
    t = np.array([r["bjd_tcb"] for r in kept])
    h = np.array([r["angle_rad"] for r in kept])
    for label, x in solutions.items():
        ba, _ = b.outer(t, x, 1.1, 25.17)
        rel = 25.17 * (ba - b.reflex(t, x[6:]))
        al, ac = forecast.scan(rel, h)
        for r, u, v in zip(kept, al, ac):
            r[label + "_al_mas"] = u
            r[label + "_ac_mas"] = v
            r[label + "_minus_pilot_al_mas"] = u - r["pilot_al_mas"]


def run(folder, base, out, work, strict):
    ip, ap = folder / "images.csv", folder / "astrometry.csv"
    images = read_csv(ip, (*AF_COLUMNS, "g_class", "ccd_row", "af19_samples"))
    astro = read_csv(ap, (*AST_COLUMNS, "obs_time_bary_corr", "parallax_factor_al"))
    kept, counts, rejected = select(images, astro)
    delta = {k: counts[k] - v for k, v in PILOT.items()}
    print("Observed file counts", counts, "differences from pilot", delta)
    if strict and any(delta.values()):
        raise ValueError("Resolve counts before reproducing the pilot")
    fits = hgca.bank(base, out)
    labels = [
        "scan_primary_fixed",
        "scan_primary_moderate",
        "scan_primary_free",
        "scan_primary_long",
    ]
    predict(kept, {tag: b.unpack(fits[tag]) for tag in labels})
    work.mkdir(parents=True, exist_ok=True)
    b.write_table(work / "window_geometry.tsv", kept)
    b.save_json(
        work / "window_selection.json",
        dict(
            source_id=str(hgca.GAIA),
            counts=counts,
            pilot_differences=delta,
            rejections=rejected,
            input_sha256=b.provenance([ip, ap, out / "hip_joint.tsv", out / "hip_refined.tsv"]),
            geometry="Predicted B minus A, no centroid fit",
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("folder", type=Path, help="Directory containing the two ESA CSV exports")
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    cli.add_argument("--work", type=Path, default=Path("work/windows"))
    cli.add_argument("--require-pilot", action="store_true")
    args = cli.parse_args()
    run(args.folder, args.base, args.out, args.work, args.require_pilot)
