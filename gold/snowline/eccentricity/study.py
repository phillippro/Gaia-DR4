"""Recreate the OpenOrbit eccentricity follow-up from the pinned candidate and pilot samples."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from catalogue import (DEFAULT_ARCHIVE, HERE, gold_audit, nss_stability, raw, require,
                       select, transitions)
from estimates import slope_tables, summarize
from predict import bootstrap_scores, scores_table, shapes
from sensitivity import DEFAULT_PILOT, load_pilot, project, summarize_pilot

REFITS = 2000


def compute(archive, pilot, refit=False):
    d, g = raw(archive)
    s = select(d, g)
    z = s.loc[s.flag_bits.eq(0)].reset_index(drop=True)
    p = load_pilot(pilot)
    tables = {"screened": s, **gold_audit(d, g, s), "transitions": transitions(z),
              **summarize(s), **slope_tables(s), **nss_stability(z), **scores_table(z),
              **summarize_pilot(p), "projection": project(p)}
    tables.update(shapes(tables, z))
    if refit:
        tables["refits"] = bootstrap_scores(z, REFITS)
    return tables


def check(name, table):
    ref = pd.read_csv(HERE / "results" / (name + ".tsv"), sep="\t")
    require(list(ref) == list(table), "Column mismatch in " + name)
    require(len(ref) == len(table), "Length mismatch in " + name)
    numerical = name in ["held_out", "density_parameters", "predictive_scores", "refits", "curves", "modes"]
    tol = 3e-5 if numerical else 1e-11
    for key in ref:
        x, y = ref[key].to_numpy(), table[key].to_numpy()
        if table[key].dtype.kind == "f":
            np.testing.assert_allclose(x, y, atol=tol, rtol=tol, err_msg=name + "." + key)
        else:
            np.testing.assert_array_equal(x, y, err_msg=name + "." + key)
    if "source_id" in ref:
        require(ref.source_id.dtype == "int64" and table.source_id.dtype == "int64",
                "Source ID precision lost in " + name)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    ap.add_argument("--pilot", type=Path, default=DEFAULT_PILOT)
    ap.add_argument("--out", type=Path, help="Write to a fresh directory instead of checking the references")
    ap.add_argument("--refit", action="store_true", help="Also regenerate the 2,000 training/test bootstraps")
    args = ap.parse_args()
    if args.out and args.out.exists():
        ap.error("Choose a new output directory")
    tables = compute(args.archive, args.pilot, args.refit)
    if args.out:
        args.out.mkdir(exist_ok=False, parents=True)
    for name, table in tables.items():
        if args.out:
            table.to_csv(args.out / (name + ".tsv"), index=False, sep="\t", float_format="%.15g")
        else:
            check(name, table)
        print("Wrote" if args.out else "Verified", name, len(table), "rows")
    if args.refit:
        print("Refitted 95% range", tables["refits"].mix_minus_beta.quantile([.025, .975]).to_list())
    else:
        print("Optional refit table skipped. Pass --refit to regenerate the 2,000 bootstraps.")


if __name__ == "__main__":
    main()
