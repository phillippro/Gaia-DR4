"""Diagnose one of the published Gaia DR4 trajectories used in the Letter.

Example: python3 community/published.py 553480551264062848
For the separate K26 tau Ceti example run community/worked_example.py.
This script never produces an adjusted data set.
"""
from dataclasses import replace
from pathlib import Path
import argparse
import json

import numpy as np
from gaia_al import rows, load_visits, orbital_terms, six_models, block_covariance

BASE = Path(__file__).resolve().parents[1] / "uniform"


def published_track(D, item):
    if str(item["source_id"]) != D.sid:
        raise ValueError("The catalog orbit and visits belong to different sources.")
    shape = [float(item[k]) for k in ("period", "eccentricity", "t_periastron")]
    F = orbital_terms(D, *shape)
    # Orbital columns use east then north. Gaia publishes A, B, F, G in mas.
    ti = 1000.0 * np.array([float(item[k + "_thiele_innes"]) for k in ("b", "a", "g", "f")])
    if not np.isfinite(ti).all():
        raise ValueError("Check all four Thiele–Innes constants.")
    return F @ ti


def diagnose(D, item, b, covariance=None):
    o = published_track(D, item)
    result = six_models(D, o, covariance)
    initial = result["models"]["M3"]["orbit_coefficients"]
    free = result["models"]["M4"]["orbit_coefficients"]
    base = result["overlap"]
    if initial is None:
        raise ValueError("The fixed orbit is not identifiable after the sky fit.")
    delta = float(b * base["scale_change_per_unit_subtracted"])
    # A direct, separate least-squares check of Eq. 3. Frozen weights throughout.
    direct = six_models(replace(D, y=D.y - b), o, covariance)
    after = direct["models"]["M3"]["orbit_coefficients"][0]
    if not np.isclose(initial[0] + delta, after, rtol=1e-8, atol=1e-9):
        raise ArithmeticError("The subtraction and projection checks disagree.")
    return {
        "source_id": D.sid,
        "run": item.get("run"),
        "bin": item.get("band"),
        "G": float(item["G"]),
        "period_days": float(item["period"]),
        "visits": len(D.t),
        "C_W": base["C"],
        "power_loss": base["common_power_loss"],
        "equivalent_offset_uas": base["equivalent_signed_offset"],
        "s_original": initial[0],
        "s_free": free[0] if free is not None else None,
        "fixed_subtraction_test": {
            "offset_uas": float(b),
            "delta_s": delta,
            "s_after": after,
            "warning": "Sensitivity only. This offset has no individual validation or predictive uncertainty.",
        },
        "units": "Each orbital coefficient multiplies the full published track.",
        "details": result,
    }


def row_for(path, sid):
    matches = [r for r in rows(path) if r["source_id"] == sid]
    if len(matches) != 1:
        raise ValueError("Expected one record for this exact source identifier.")
    return matches[0]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source_id", help="Gaia DR4 source ID from uniform/results/orbits.tsv.")
    p.add_argument("--rho", type=float, help="Within-group correlation in [0,1).")
    p.add_argument(
        "--offset", type=float, help="Test one signed shift in μas. Default uses the bin median."
    )
    args = p.parse_args()
    sid = args.source_id
    item = row_for(BASE / "results/roster.tsv", sid)
    if item["run"] == "reference":
        p.error("A comparison star has no orbit in this study.")
    if row_for(BASE / "results/coverage.tsv", sid)["status"] != "ok":
        p.error("This source failed the coverage requirements.")
    if args.offset is None:
        field = [
            float(r["offset"])
            for r in rows(BASE / "results/field.tsv")
            if r["band"] == item["band"]
        ]
        b = float(np.median(field))
    else:
        b = args.offset
    if not np.isfinite(b):
        p.error("Supply a finite offset in microarcseconds.")
    visit_rows = (r for r in rows(BASE / "input/visits.tsv.gz") if r["source_id"] == sid)
    D = load_visits(visit_rows)
    cov = block_covariance(D, args.rho) if args.rho is not None else None
    report = diagnose(D, item, b, cov)
    report["assumed_rho"] = args.rho
    report["offset_origin"] = "primary bin median" if args.offset is None else "user-specified"
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
