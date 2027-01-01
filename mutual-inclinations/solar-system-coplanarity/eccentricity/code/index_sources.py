"""Audit the primary sample against an optional copy of the orbit study data.

Emit one row of identifiers and counts per host, without time series. The
input is the reduced parent data directory, not a Gaia archive download.
"""
import argparse
from collections import defaultdict
import csv
from math import floor
from pathlib import Path
import sys

from compare import read, rows

SERIES = {"base": "cls", "additional": "extension/velocities", "outside": "outside",
          "targeted": "targeted", "complete": "complete", "augmented": "augmented"}


def table(root, name):
    with (root / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def catalogue(row, series):
    if series == "base":
        return "Rosenthal2021"
    if series == "outside":
        return {"harps": "Perdelwitz2024", "keck": "Teklu2025"}[row["inst"].split("_")[0]]
    return row["catalog"]


def inventory(root):
    targets = {}
    for name in ("targets_dr4", "extension/targets"):
        for r in table(root, name):
            if r["host"] in targets:
                raise ValueError("Duplicate Gaia target " + r["host"])
            targets[r["host"]] = r["source_id"]
    hip = {r["host"]: r for r in read("hip_java_audit")}
    for folder in ("", "extension/"):
        for h in table(root, folder+"hip"):
            if h["host"] in hip:
                audit = hip[h["host"]]
                if (h["source_id"] != targets[h["host"]] or h["hip"] != audit["hip"]
                        or h["early_epoch_use"] != "hipparcos" or int(h["repaired"])):
                    raise ValueError("Unexpected Hipparcos match for " + h["host"])
    rv = defaultdict(lambda: defaultdict(set))
    sources = defaultdict(set)
    for series, filename in SERIES.items():
        for r in table(root, filename):
            if r["use"] != "True":
                continue
            key = (series, r["host"])
            rv[key][r["inst"]].add(floor(float(r["bjd"])))
            sources[key, r["inst"]].add(catalogue(r, series))
    for record in rows(read("checked", "inputs"), sample="checked82"):
        name, series = record["host"], record["series"]
        key = series, name
        instruments = {i: len(dates) for i, dates in rv[key].items() if len(dates) >= 2}
        n_rv = sum(instruments.values())
        labels = sorted({s for i in instruments for s in sources[key, i]})
        folder = "extension/" if series == "additional" else "gaia/"
        positions = list(table(root, folder + name))
        n_gaia = len(positions)
        if len({r["transit_id"] for r in positions}) != n_gaia:
            raise ValueError("Duplicate Gaia transit for " + name)
        if (n_rv, n_gaia, int(name in hip)) != tuple(int(record[k]) for k in ("n_rv", "n_gaia", "hip")):
            raise ValueError(f"Counts do not match for {name}, found {n_rv} RV nights and {n_gaia} transits")
        if not targets[name].isdigit() or not labels or min(int(r["n"]) for r in positions) < 5:
            raise ValueError("Incomplete identification for " + name)
        yield dict(host=name, pair=record["pair"], gaia_dr4_source_id=targets[name],
                   hip_used=hip.get(name, {}).get("hip", ""), n_gaia=n_gaia,
                   n_ccd=sum(int(r["n"]) for r in positions), n_rv=n_rv,
                   rv_sources="|".join(labels),
                   rv_nights_by_group="|".join(f"{i}={instruments[i]}" for i in sorted(instruments)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    records = list(inventory(parser.parse_args().data))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
