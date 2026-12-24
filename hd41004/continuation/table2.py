"""Optional offline validation and refit using a complete Zucker et al. (2004) TSV.

This command needs the actual VizieR export. It never fills missing B velocities
with model predictions and it does not combine overlapping reductions.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

import binary as b
import pairs
import speckle as sp


def read_vizier(path):
    """Read a single complete JD, RVA, RVB table by column names and units."""
    header = None
    units = False
    rows = []
    with path.open(encoding="utf-8-sig") as stream:
        for line in csv.reader(stream, delimiter="\t"):
            if not any(field.strip() for field in line):
                continue
            if line[0].lstrip().startswith("#"):
                continue
            names = [field.strip() for field in line]
            if header is None:
                if {"JD", "RVA", "RVB"}.issubset(names):
                    header = [names.index(k) for k in ("JD", "RVA", "RVB")]
                continue
            if len(names) <= max(header):
                raise ValueError("Truncated VizieR row")
            part = [names[j] for j in header]
            if not units:
                if part != ["d", "km/s", "km/s"]:
                    raise ValueError("Expected days and km/s for both components")
                units = True
                continue
            if all(field and set(field) == {"-"} for field in part):
                continue
            if not all(part):
                raise ValueError("Missing component. Do not fill with a fitted orbit")
            rows.append([float(value) for value in part])
    x = np.array(rows, dtype=float)
    if x.shape != (149, 3) or not np.all(np.isfinite(x)) or len(np.unique(x[:, 0])) != 149:
        raise ValueError("Need 149 unique epochs with finite values in both columns")
    x = x[np.argsort(x[:, 0])]
    if np.any((x[:, 1:] < 20) | (x[:, 1:] > 65)):
        raise ValueError("Check the HD 41004 identity and velocity scale")
    return x[:, 0], x[:, 1] * 1000.0, x[:, 2] * 1000.0


def align(data, table):
    (t, y), (tb, yb), rel = data
    jd, primary, secondary = table
    indices, dt = pairs.match(t, jd)
    if len(indices) != len(jd) or np.max(np.abs(primary[indices] - y)) > 0.51:
        raise ValueError("Check A velocity differences before using this reduction")
    old, _ = pairs.match(tb, jd)
    return (
        ((jd, primary), (jd, secondary), rel),
        dict(
            n_old_B=len(tb),
            n_new_B=len(jd),
            max_JD_difference_s=dt.max(),
            max_A_difference_mps=np.max(abs(primary[indices] - y)),
            old_B_overlap_rms_difference_mps=pairs.rms(secondary[old] - yb),
            new_B_epochs=len(jd) - len(tb),
        ),
    )


def run(folder, path, base, out):
    current = b.load(folder)
    full, report = align(current, read_vizier(path))
    out.mkdir(parents=True, exist_ok=True)
    b.save_json(
        out / "validated.json",
        dict(
            **report,
            source="J/A+A/426/695/table2",
            input_sha256=b.provenance(
                [path] + [folder / n for n in b.FILES] + [base / "fixed.tsv", base / "free.tsv"]
            ),
        ),
    )
    starts = sp.audit.starts(base)
    # Keep the same nine relative rows, bounds and weights for this one change.
    model = b.Joint(full)
    for name, period in [("fixed", 963.0), ("free", None)]:
        fits = b.trials(model, starts, period)
        b.write_table(out / f"full_B_{name}.tsv", fits)
        starts.append(b.unpack(fits[0]))
        print(name, "B period and RMS", fits[0]["P_B_d"], fits[0]["rms_B_mps"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("tsv", type=Path)
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("work/complete_table2"))
    args = cli.parse_args()
    run(args.data, args.tsv, args.base, args.out)
