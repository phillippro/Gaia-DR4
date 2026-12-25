"""Select short NACO sequences outside the published table and comparison nights."""
import argparse
import json
from collections import defaultdict
from pathlib import Path

from inventory import read

BA = "6412596012147286784"
BB = "6412596012148550528"


def frames():
    published = {r["date"] for r in read("input/indi_log.csv")}
    by = defaultdict(list)
    for row in read("raw/es_009_science.csv"):
        if (
            row["instrument"] != "NAOS+CONICA"
            or row["dp_tech"] != "IMAGE,JITTER"
            or row["dp_type"] != "OBJECT"
        ):
            continue
        date = row["dp_id"][5:15]
        band = row["filter_path"]
        if band not in ("J", "H", "Ks"):
            continue
        by[date, band].append(row)
    for (date, band), group in sorted(by.items()):
        for j, row in enumerate(sorted(group, key=lambda r: r["dp_id"])):
            yield dict(
                key="ib_" + date.replace("-", "") + "_" + band + "_%02d" % j,
                date=date,
                band=band,
                control=date in published,
                index=j,
                n=len(group),
                **row
            )


def standards():
    by = defaultdict(list)
    for row in read("raw/ibcal_meta.csv"):
        if (
            row["object"] != "HD208372"
            or row["filter_path"] != "J"
            or row["dp_tech"] != "IMAGE,JITTER"
        ):
            continue
        day = row["dp_id"][5:15]
        by[day].append(row)
    for date, group in sorted(by.items()):
        for j, row in enumerate(sorted(group, key=lambda r: r["dp_id"])):
            yield dict(
                key="ibstd_" + date.replace("-", "") + "_J_%02d" % j,
                date=date,
                band="J",
                control=False,
                index=j,
                n=len(group),
                **row
            )


def build(args):
    nights = set(args.nights)
    for r in standards() if args.standards else frames():
        if nights and r["date"] not in nights:
            continue
        if r["band"] not in args.bands:
            continue
        if args.pilot and r["index"] != r["n"] // 2:
            continue
        key = r["key"]
        data = dict(
            key=key,
            service="eso",
            url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
            path="scratch/" + key + ".fits",
            targets=[BA, BB],
        )
        Path("queries", key + ".json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("nights", nargs="*")
    p.add_argument("--bands", nargs="+", default=["J"])
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--standards", action="store_true")
    build(p.parse_args())
