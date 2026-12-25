"""Extract the exact IDs used for comparison and split the public RV injection archive by star.
This step needs the sibling selection study. Study tables can then be read without it.
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import re
import tarfile
from collections import Counter
from shutil import copyfile

from extract import write, table, SELECT, ROOT

# Files in arXiv:2508.08374v1. Ignore inactive TeX rows and keep only host identifiers.
AN = {
    "stellar_long": (111, "b46e989120545dc99097c678e7ceb4fb8a47fc13052c4d91017b27ef7830179a"),
    "substellar": (45, "2d616113a7366858283866143214d367ac55f8497259e133796df1c080cce5d7"),
}
ZONES = (
    ("warm", 0.1, 1.0),
    ("transition", 1.0, 2.0),
    ("middle", 2.0, 5.0),
    ("cold", 5.0, 10.0),
    ("wide", 10.0, 20.0),
)
MASS = ((0.3, 5), (5, 20))


def lookup_an(path, out):
    with (ROOT / "inputs/hgca.tsv").open() as f:
        hip = {int(x["hip_id"]) for x in csv.DictReader(f, delimiter="\t")}
    found = []
    with tarfile.open(path, "r:*") as tar:
        for name, (n, checksum) in AN.items():
            raw = tar.extractfile("table_" + name + ".tex").read()
            if hashlib.sha256(raw).hexdigest() != checksum:
                raise ValueError("Recheck table version")
            keys = [
                int(re.match(r"\s*(\d+)", s).group(1))
                for s in raw.decode().splitlines()
                if "&" in s and re.match(r"^\s*\d+", s)
            ]
            if len(keys) != n:
                raise ValueError("An et al. record count")
            counts = Counter(keys)
            found += [(i, name, counts[i]) for i in sorted(set(keys) & hip)]
    write(out / "an.tsv", ["hip", "table", "rows"], found)


def rvtable(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def shared(out):
    """Flag the target and detection overlaps with the original nearby census."""
    import sys

    sys.path.insert(0, str(SELECT))
    from volume import parent

    frame = parent()
    eligible = set(map(int, frame.loc[frame.eligible, "source_id"]))
    rows = rvtable(SELECT / "results/volume_nss_pairs.tsv")
    oo = {int(v["source_id"]) for v in rows if v["selected"] == "True"}
    nss = {int(v["source_id"]) for v in rows if v["nss_selected"] == "True"}
    if (len(eligible), len(oo), len(nss)) != (339385, 448, 837) or not (oo | nss) <= eligible:
        raise ValueError("Unexpected survey size")
    ids = {
        int(r["source_id"])
        for f in ("dr4", "dr4more")
        for r in table(ROOT / ("inputs/" + f + ".csv"))
    }
    write(
        out / "shared.tsv",
        ["source_id", "in_parent", "in_448", "in_837"],
        [(k, int(k in eligible), int(k in oo), int(k in nss)) for k in sorted(ids)],
    )
    print("Including all neighbour rows", len(ids & eligible), len(ids & oo), len(ids & nss))


def survey(out):
    import numpy as np
    import pyarrow.parquet as pq

    ref = SELECT / "inputs"
    manifest = {
        s.split("  ", 1)[1]: s.split("  ", 1)[0]
        for s in (ref / "SHA256SUMS").read_text().splitlines()
    }
    for file in (
        "legacy/stars.tsv",
        "legacy/signals.tsv",
        "legacy/injections.parquet",
        "release/source_ids.parquet",
    ):
        if hashlib.sha256((ref / file).read_bytes()).hexdigest() != manifest[file]:
            raise ValueError("Recheck " + file)
    for file in ("stars.tsv", "signals.tsv"):
        target = out / file
        if target.exists():
            raise FileExistsError(target)
        copyfile(ref / "legacy" / file, target)
    oo = pq.read_table(ref / "release/source_ids.parquet", columns=["source_id"])[
        "source_id"
    ].to_numpy()
    if len(oo) != 4141690 or oo.dtype.kind not in "iu":
        raise ValueError("Release identifiers")
    sources = sorted(
        {
            int(r["source_id"])
            for name in ("dr4", "dr4more")
            for r in table(ROOT / ("inputs/" + name + ".csv"))
        }
    )
    keep = set(map(int, oo[np.isin(oo, np.asarray(sources, dtype=np.int64))]))
    write(
        out / "openorbit.tsv", ["source_id", "in_release"], [(s, int(s in keep)) for s in sources]
    )
    stars = {
        r["name"]: float(r["mass_c"]) for r in rvtable(out / "stars.tsv") if r["dwarf"] == "True"
    }
    z = pq.read_table(ref / "legacy/injections.parquet").to_pydict()
    if len(z["name"]) != 90654 or len(stars) != 546:
        raise ValueError("CLS parent or trial sample")
    counts = Counter()
    hits = Counter()
    for k, name in enumerate(z["name"]):
        if name not in stars:
            continue
        a = z["inj_au"][k]
        if not 5 <= z["inj_mj"][k] < 20:
            raise ValueError("Wrong projection interval")
        ok = (
            z["recovered"][k]
            and abs(z["rec_period"][k] / z["inj_period"][k] - 1.0) <= 0.05
            and 5 <= z["fit_mj"][k] < 20
        )
        offset = math.log10(a / (2.7 * stars[name]))
        labels = [tag for tag, low, high in ZONES if low <= a < high]
        for tag, low, high in (
            ("inside", -0.225, -0.075),
            ("line", -0.075, 0.075),
            ("outside", 0.075, 0.225),
        ):
            if low <= offset < high:
                labels.append(tag)
        for tag in labels:
            counts[name, tag] += 1
            hits[name, tag] += int(ok)
    write(
        out / "rv_trials.tsv",
        ["name", "region", "trials", "hits"],
        [(name, region, n, hits[name, region]) for (name, region), n in sorted(counts.items())],
    )
    print(len(stars), "targets", len(sources), "IDs including neighbours,", len(keep), "in release")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, help="arXiv source archive for An et al.")
    p.add_argument("--survey", action="store_true")
    p.add_argument("--shared", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.archive:
        lookup_an(args.archive, args.out)
    if args.survey:
        survey(args.out)
    if args.shared:
        shared(args.out)
