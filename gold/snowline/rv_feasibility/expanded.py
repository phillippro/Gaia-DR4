"""Reduce the public CLSI release for the lower minimum-mass comparison.

Use the Git archive for commit 689d49178f8cab5a0c8d5291035786423c530953.
No tar members are executed or extracted to disk. All stellar denominators
are set from the original selection/legacy study.
"""
import argparse
import csv
import gzip
import io
import math
import tarfile
from collections import Counter, defaultdict
from hashlib import sha1
from pathlib import Path

from extract import ROOT, write
from reduce import ZONES

COMMIT = "689d49178f8cab5a0c8d5291035786423c530953"
EARTHS = 317.8284065946748
PFX = "completeness/recoveries_all/"
SUFFIX = "_recoveries.csv"
GROUPS = ((0.3, 5), (5, 20), (0.3, 20))


def load(tab):
    with (ROOT / "inputs" / tab).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def blocks(path):
    pins = {r["path"]: r["sha1"] for r in load("sources.tsv")}
    pins["legacy_tables/trend_list.csv"] = "3f30be2a322ffa32dbe05cd510ba9605249c25b8"
    seen = set()
    with tarfile.open(path, "r|*") as tar:
        for member in tar:
            folder, _, key = member.name.partition("/")
            if key not in pins:
                continue
            if key in seen or not member.isfile() or folder != "CLSI-" + COMMIT:
                raise ValueError("Check CLS file " + key)
            raw = tar.extractfile(member).read()
            if sha1(b"blob " + str(len(raw)).encode() + bytes(1) + raw).hexdigest() != pins[key]:
                raise ValueError("Source changed " + key)
            seen.add(key)
            yield key, raw
    if seen != set(pins) or len(seen) != 723:
        raise ValueError("Incomplete archive")


def process(path, out):
    stars = {r["name"]: r for r in load("stars.tsv") if r["dwarf"] == "True"}
    trials, hits = Counter(), Counter()
    times = defaultdict(list)
    count = 0
    for key, raw in blocks(path):
        if key == "legacy_tables/trend_list.csv":
            if raw != (ROOT / "inputs/trend_list.csv").read_bytes():
                raise ValueError("CLS trends changed")
        if key == "legacy_tables/legacy_data.csv":
            for r in csv.DictReader(io.StringIO(raw.decode())):
                if r["name"] in stars:
                    times[r["name"]].append(
                        [r[f] for f in ("jd", "mnvel", "errvel", "sval", "tel")]
                    )
        if not key.startswith(PFX):
            continue
        name = key[len(PFX) : -len(SUFFIX)]
        data = csv.DictReader(io.StringIO(raw.decode()))
        ids = set()
        for r in data:
            index = int(r["Unnamed: 0"])
            if index in ids:
                raise ValueError("Repeated trial")
            ids.add(index)
            count += 1
            if name not in stars:
                continue
            mass = float(r["inj_msini"]) / EARTHS
            if not 0.3 <= mass < 20:
                continue
            a = float(r["inj_au"])
            offset = math.log10(a / (2.7 * float(stars[name]["mass_c"])))
            labels = [tag for tag, lo, hi in ZONES if lo <= a < hi]
            for tag, lo, hi in (
                ("inside", -0.225, -0.075),
                ("line", -0.075, 0.075),
                ("outside", 0.075, 0.225),
            ):
                if lo <= offset < hi:
                    labels.append(tag)
            if r["recovered"] not in ("True", "False"):
                raise ValueError("Unknown recovery flag")
            right = (
                r["recovered"] == "True"
                and abs(float(r["rec_period"]) / float(r["inj_period"]) - 1) <= 0.05
            )
            measured = float(r["rec_msini"]) / EARTHS if right else math.nan
            for low, high in GROUPS:
                if low <= mass < high:
                    for label in labels:
                        k = name, low, high, label
                        trials[k] += 1
                        hits[k] += int(right and low <= measured < high)
        if len(ids) != 1000:
            raise ValueError("Trial number " + name)
    if count != 719000 or set(times) != set(stars):
        raise ValueError("Sample changed")
    original = {
        (r["name"], 5, 20, r["region"]): (int(r["trials"]), int(r["hits"]))
        for r in load("rv_trials.tsv")
    }
    if original != {k: (n, hits[k]) for k, n in trials.items() if k[1:3] == (5, 20)}:
        raise ValueError("Heavy comparison differs from earlier sample")
    write(
        out / "full_trials.tsv",
        ["name", "lo", "hi", "zone", "trials", "hits"],
        [(*k, n, hits[k]) for k, n in sorted(trials.items())],
    )
    text = io.StringIO()
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(["name", "jd", "mnvel", "errvel", "sval", "tel"])
    for name, data in sorted(times.items()):
        if len(data) != int(stars[name]["visits"]):
            raise ValueError("RV visits changed for " + name)
        for r in sorted(data, key=lambda d: float(d[0])):
            writer.writerow([name, *r])
    with (out / "velocities.tsv.gz").open("xb") as f:
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:
            gz.write(text.getvalue().encode("utf-8"))
    print(
        count,
        "CLS trials checked,",
        len(trials),
        "cells,",
        sum(map(len, times.values())),
        "velocities for",
        len(stars),
        "stars. All original 5 to 20 results matched.",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    process(args.archive, args.out)
