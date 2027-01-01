"""Reproduce the statistical power bounds from the 697 observing designs.

No measured velocities, positions or planet catalogue are read. The distances
are upper bounds for deliberately simple binary alternatives. The results
are neither discovery rates nor estimates of the occurrence of aligned pairs.
"""
import argparse
import csv
import gzip
from collections import defaultdict
from math import ceil, expm1, fsum, log1p, isfinite

from compare import ROOT, power_limit

METHODS = ("curvature", "free_sky", "known")


def designs():
    grouped = defaultdict(dict)
    with gzip.open(ROOT / "inputs/power_distances.csv.gz", "rt", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["schedule"], float(row["floor"]), row["angle"])
            if row["calendar"] in grouped[key]:
                raise ValueError(f"Duplicate design within {key}")
            value = {k: float(row[k]) for k in METHODS}
            if any(v < 0 or not isfinite(v) for v in value.values()):
                raise ValueError("Signal-distance bounds must be nonnegative and finite")
            grouped[key][row["calendar"]] = value
    if len(grouped) != 16 or any(len(d) != 697 for d in grouped.values()):
        raise ValueError("The design matrix is incomplete")
    if len({frozenset(d) for d in grouped.values()}) != 1:
        raise ValueError("Observing schedules do not refer to the same hosts")
    return grouped


def log_second_moment(distance, null=.05, alternative=.025):
    if not 0 < null < 1 or not 0 <= alternative <= 1:
        raise ValueError("Invalid incidence")
    cap = log1p(1/(null*(1-null)))
    return log1p((alternative-null)**2 * expm1(min(distance**2, cap)))


def estimates():
    for (schedule, floor, angle), data in designs().items():
        for method in METHODS:
            terms = [log_second_moment(r[method]) for r in data.values()]
            combined = fsum(terms)
            goal = log1p((.80-.05)**2/(.05*.95))
            yield dict(schedule=schedule, floor=floor, angle=angle, method=method,
                       n=len(terms), info=combined, max_power=power_limit(combined),
                       sets=ceil(goal/combined), best_n=ceil(goal/max(terms)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angle", choices=("solar", "five"), default="solar")
    parser.add_argument("--formal", action="store_true", help="Remove both measurement floors")
    parser.add_argument("--method", choices=METHODS, default="free_sky")
    args = parser.parse_args()
    for entry in estimates():
        if (entry["angle"], entry["floor"], entry["method"]) == (
                args.angle, 0.0 if args.formal else 0.1, args.method):
            print(f"{entry['schedule']:12s}  maximum power {entry['max_power']:.3%}"
                  f"  at least {entry['sets']} independent sets for 80% power")
