"""Vary the calibration sky coverage at fixed targets. No new samples.

Use each of the 12 base HEALPix cells in turn. Re-estimate both prescriptions
without its comparison stars, then predict the same 31 bright central orbits.
The minimum and maximum across folds describe sensitivity, not uncertainty
intervals. Also report counts *within* the omitted region. The spatial signs
need not be statistically independent.
"""
import argparse
from pathlib import Path

import numpy as np
from select_stars import OUT, LABELS, read, save, dump
from summarize import col
from gradient import line


def incomplete_draw_bounds(path, fields):
    """Sharp bounds on the drawn-sample median with arbitrary missing offsets.

    This holds the observed offsets fixed, irrespective of why stars failed.
    It does not address stars with no public data outside the draw.
    """
    bounds = []
    for row in read(path / "flow.tsv"):
        if row["run"] != "reference":
            continue
        k = row["band"]
        v = col([s for s in fields if s["band"] == k], "offset")
        n = int(row["drawn"])
        missed = n - len(v)
        assert int(row["used"]) == len(v) and 0 <= missed < len(v)
        lo = np.median(np.r_[v, np.full(missed, -np.inf)])
        hi = np.median(np.r_[v, np.full(missed, np.inf)])
        # Independent order-statistic check, averaging the middle pair for even n.
        l, r = (n - 1) // 2, n // 2
        q = np.sort(v)
        assert np.isclose(lo, (q[l - missed] + q[r - missed]) / 2)
        assert np.isclose(hi, (q[l] + q[r]) / 2)
        bounds.append(
            dict(
                band=k,
                drawn=n,
                retained=len(v),
                missing=missed,
                median_kept=np.median(v),
                lower_possible=lo,
                upper_possible=hi,
            )
        )
    assert [r["band"] for r in bounds] == LABELS
    save(path / "attrition_bounds.tsv", bounds)


def test(path):
    fields = list(read(path / "field.tsv"))
    incomplete_draw_bounds(path, fields)
    central = [
        r for r in read(path / "orbits.tsv") if float(r["G"]) < 4 and r["interval"] == "year"
    ]
    assert len(central) == 31
    reg = col(central, "region").astype(int)
    shape = col(central, "slope")
    bright = col(central, "G")
    amp = col(central, "scale")
    assert (amp > 0).all()
    is_pos = col(central, "C") > 0
    assert (is_pos == (shape > 0)).all()
    records = []
    for omit in range(12):
        inside = reg == omit
        stats = dict(
            region=omit,
            n=int(sum(inside)),
            positive=int(sum(inside & is_pos)),
            other_n=int(sum(~inside)),
            other_positive=int(sum(~inside & is_pos)),
        )
        y = np.empty((2, len(central)))
        for i, k in enumerate(LABELS[:2]):
            keep = [r for r in fields if r["band"] == k and int(r["region"]) != omit]
            x, b = col(keep, "G"), col(keep, "offset")
            m = np.median(b)
            a, slope = line(x, b)
            mask = (bright < 3) if i == 0 else (bright >= 3)
            y[0, mask] = m
            y[1, mask] = a + slope * bright[mask]
            stats["training_n_" + str(i + 1)] = len(x)
            stats["median_b_" + str(i + 1)] = m
        for v, method in zip(y, ["bin", "line"]):
            shift = shape * v
            stats[method + "_reductions"] = int(sum(shift < 0))
            stats[method + "_percent"] = float(100.0 * np.median(abs(shift)))
            stats[method + "_cross_zero"] = int(sum(amp + shift < 0))
        records.append(stats)
    assert sum(r["n"] for r in records) == len(central)
    assert sum(r["positive"] for r in records) == int(sum(is_pos))
    result = {
        "regions_positive_majority": sum(2 * r["positive"] > r["n"] for r in records),
        "region_counts": [[r["positive"], r["n"]] for r in records],
        "method": "Refit each calibration without a sky region. Apply to all 31 fixed tracks. Report extrema only.",
    }
    for key in (
        "n",
        "bin_reductions",
        "line_reductions",
        "bin_percent",
        "line_percent",
        "bin_cross_zero",
        "line_cross_zero",
    ):
        y = [r[key] for r in records]
        result[key] = [min(y), max(y)]
    save(path / "sky_check.tsv", records)
    dump(path / "sky_check.json", result)
    print(result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preview", type=Path)
    args = p.parse_args()
    if args.preview:
        assert args.preview.resolve() != OUT.resolve()
    test(args.preview or OUT)
