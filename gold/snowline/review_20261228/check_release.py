"""Check the Dec 28 data, tables and cross-matches offline using Python 3.9+."""
import argparse
import csv
import gzip
import hashlib
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent


def read(path):
    path = ROOT / path
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def index(rows, key="name"):
    result = {r[key]: r for r in rows}
    assert len(result) == len(rows) and "" not in result, key
    return result


def verify_files():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        path = ROOT / name
        assert name not in seen and ROOT in path.resolve().parents, name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Missing or modified file: {name}")
        seen.add(name)
    expected = {p.relative_to(ROOT).as_posix() for sub in ("code", "data", "results", "zhang", "zhang/inputs", ".")
                for p in (ROOT / sub).iterdir() if p.is_file()
                and p.suffix in {".py", ".md", ".txt", ".tsv", ".csv", ".gz", ".pdf"}}
    assert expected == seen, sorted(expected ^ seen)
    assert len(list((ROOT / "results").glob("*.csv"))) == 26
    print(f"Verified SHA-256 for {len(seen)} files including 26 reference tables.", flush=True)


def signals_for(signals, members, mass, radius):
    return [r for r in signals if r["name"] in members and r["status"] in ("K", "C")
            and mass <= float(r["mass_med"]) < 13 and radius <= float(r["axis_med"]) < 10]


def orbits(rows):
    return Counter((r["name"], int(float(r["pl_index"]))) for r in rows)


def selections():
    stars = index(read("data/stars.csv"))
    signals = read("data/signals.csv")
    dwarfs = {s for s, r in stars.items() if .6 <= float(r["mass_c"]) <= 1.2 and float(r["logg_c"]) > 4}
    masses = {r["host"].lower().removeprefix("hd"): float(r["Ms3"]) for r in read("data/b3.csv")
              if r["best"] == "CLS" and .6 <= float(r["Ms3"]) <= 1.2}
    cls = set(masses)
    assert (len(stars), len(signals), len(dwarfs), len(cls), len(dwarfs & cls)) == (719, 330, 505, 342, 324)
    membership = index(read("results/membership_719.csv"))
    assert membership.keys() == stars.keys()
    for name, members in (("in505", dwarfs), ("in342", cls)):
        assert {k for k, r in membership.items() if r[name] == "True"} == members
    small = signals_for(signals, dwarfs, 3, .5)
    main = signals_for(signals, cls, .3, 1)
    assert orbits(small) == orbits(read("results/supp16.csv"))
    assert orbits(main) == orbits(read("results/main_CLS52.csv"))
    assert len(small) == 16 and len({r["name"] for r in small}) == 14
    assert len(main) == 52 and len({r["name"] for r in main}) == 44
    low = {k for k, v in masses.items() if v <= .8}
    assert len(low) == 92 and [r["name"] for r in main if r["name"] in low] == ["219134"]
    widths = read("results/widths.csv")
    for h, counts in ((.075, [2, 2, 3]), (.1, [2, 5, 2])):
        y = [math.log10(float(r["axis_med"]) / (2.7 * float(stars[r["name"]]["mass_c"]))) for r in small]
        assert [sum(k*h <= v < (k+2)*h for v in y) for k in (-3, -1, 1)] == counts
        row, = [r for r in widths if r["sample"] == "505_CLS" and float(r["mass_min"]) == 3
                and float(r["a_min"]) == .5 and float(r["w"]) == h]
        assert row["counts"] == "/".join(map(str, counts)) and float(row["lo"]) < 0 < float(row["hi"])
        rates = [100*n / (505*2*h*math.log(10)*float(row["C_"+b])) for n, b in zip(counts, "LCR")]
        assert abs(rates[1] - (rates[0]+rates[2])/2 - float(row["gap"])) < 1e-7
    print("Rebuilt both CLS selections, their 324-star overlap and the two central counts.", flush=True)
    return dwarfs, cls, low, main


def trials(dwarfs, cls):
    checks = Counter()
    with gzip.open(ROOT / "data/trial_cells.csv.gz", "rt", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            checks["records"] += 1
            name = r["name"]
            assert (int(r["b_cell"]) != -1) == (name in cls)
            assert r["recovered"] in ("True", "False")
            hit = int(r["recovered"] == "True")
            if name in dwarfs and r["mass_band"] == "2":
                checks["dwarf"] += 1
                checks["dwarf_hit"] += hit
            if name in cls and int(r["abin"]) >= 0:
                checks["main"] += 1
                checks["main_hit"] += hit
    assert checks == dict(records=100296, dwarf=27245, dwarf_hit=23215, main=36710, main_hit=27058), checks
    print("Verified 100,296 trial records and the recovery counts for both samples.", flush=True)


def overlap(main):
    hosts = index(read("zhang/inputs/hosts.tsv"), "source_id")
    reduced = index(read("data/zhang_hosts.csv"), "source_id")
    assert {k: v["host"] for k, v in hosts.items()} == {k: v["host"] for k, v in reduced.items()}
    matches = read("results/cls_zhang.csv")
    assert orbits(matches) == orbits(main)
    ids = index(read("data/cls_dr4.csv"))
    for r in matches:
        dr4 = ids.get(r["name"], {}).get("dr4_source_id", "")
        assert r["dr4_source_id"] == dr4 and (r["by_id"] == "True") == (dr4 in hosts)
        if r["by_id"] == "True":
            assert dr4 == r["source_id"] and r["linked"] == "True"
        if r["linked"] == "True":
            assert hosts[r["source_id"]]["host"] == r["Zhang"]
    common = [r for r in matches if r["linked"] == "True"]
    assert [r["host"] for r in common if r["by_id"] != "True"] == ["HD169830"]
    pairs = {n for n, k in Counter(r["name"] for r in main).items() if k == 2}
    assert len(common) == 26 and len({r["name"] for r in common}) == 18
    assert len(pairs) == 8 and pairs <= {r["name"] for r in common}
    print("Verified 18 common hosts, including all eight double detections.", flush=True)


def schedules(low, standalone):
    inputs = index(read("data/schedules.csv"))
    joint = {k for k, r in inputs.items() if r["n_gaia"]}
    pilot = {k for k, r in inputs.items() if r["pilot27"] == "True"}
    assert len(inputs) == 719 and len(joint) == 490 and len(pilot) == 27
    targets = index(read("results/low_mass_81.csv"))
    assert len(targets) == 81 and targets.keys() == ((low & joint) - pilot)
    assert sum(r["rv_all"] == "True" for r in targets.values()) == 78
    if not standalone:
        for name, members in (("joint", joint), ("pilot27", pilot)):
            original = index(read(PROJECT / "postdoc" / "worklists" / (name + ".tsv")))
            assert original.keys() == members
            for k, r in original.items():
                assert all(float(inputs[k][c]) == float(r[c]) for c in ("n_gaia", "gaia_span_d"))
        candidates = index(read(PROJECT / "selection/results/volume_detections.tsv"), "source_id")
        assert index(read("data/gaia_448.csv"), "source_id").keys() == candidates.keys()
    print("Verified 81 low-mass targets outside the pilot.", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable scientific checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--standalone", action="store_true", help="Skip comparisons with the parent project")
    options = parser.parse_args()
    verify_files()
    dwarfs, cls, low, main_sample = selections()
    trials(dwarfs, cls)
    overlap(main_sample)
    schedules(low, options.standalone)
    subprocess.run([sys.executable, "-B", "zhang/audit.py"], cwd=ROOT, check=True)
    if options.standalone:
        print("Standalone check passed. Parent Gaia, RV worklists and pilot-code comparisons skipped.")
    else:
        subprocess.run([sys.executable, "-B", "zhang/crosscheck.py", str(PROJECT)], cwd=ROOT, check=True)
        print("Release checks passed, including parent Gaia and RV comparisons.")


if __name__ == "__main__":
    main()
