"""Verify the December 2026 release without changing the checkout. Python 3.9+."""
import argparse
from collections import Counter
import ast
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
TARGET = "1310908754150989824"
NAMES = {"hd": "HD 100269", "gj": "GJ 490 A", "tau": "V1096 Tau",
         "st": "StKM 1-1369", "nu": "ν¹ Col", "long": "HD 188164"}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def ids(table):
    keys = {r["source_id"] for r in table}
    require(len(table) == len(keys) and all(k.isdecimal() for k in keys), "ID error")
    return keys


def files():
    result = []
    for item in (HERE / "FOLLOWUP_SHA256SUMS").read_text().splitlines():
        digest, name = item.split("  ", 1)
        path = HERE / name
        require(path.resolve().is_relative_to(HERE) and path.is_file(), name)
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, name)
        if path.suffix == ".py":
            ast.parse(path.read_text(), filename=name)
        if path.suffix in {".zip", ".npz"}:
            with zipfile.ZipFile(path) as z:
                require(z.testzip() is None, name)
        if path.suffix == ".md":
            for link in re.findall(r"\]\(([^)]+)\)", path.read_text()):
                if link.startswith(("https://", "http://", "#")):
                    continue
                require((path.parent / link.split("#")[0]).exists(), f"{name} → {link}")
        result.append(name)
    require(len(result) == len(set(result)), "Repeated manifest path")
    print(f"Checked {len(result)} files, local report links, Python syntax and archives.", flush=True)
    return result


def check(root):
    s = root / "survey"
    g = s / "validation/ground"
    d = g / "deep"
    r = d / "results"
    z = rows(s / "output/all_systems.csv")
    keys = ids(z)
    require(len(z) == 1102 and keys == ids(rows(root / "K2A0_1102.csv")), "Survey coverage")
    require(sum(int(a["n"]) for a in z) == 99339, "Transit count")
    require((s / "input/K2A0_1102.csv").read_bytes() ==
            (root / "K2A0_1102.csv").read_bytes(), "Archived sample")
    require(Counter(a["side"] for a in rows(s / "input/sample.csv")) == {"0": 551, "1": 551},
            "Cluster split")
    page = (s / "output/explorer.html").read_text()
    explorer = json.loads(page.split("const D=", 1)[1].split(";\nconst el=", 1)[0])
    require(ids(explorer) == keys, "Explorer coverage")
    current = {a["source_id"] for a in z if a["fit_ok"] == "True" and float(a["bic"]) > 20}
    old = {a["source_id"] for a in z if a["old_flag"] == "True"}
    require(len(current) == 47 and len(old) == 34 and len(current-old) == 21, "Flag counts")
    require(ids(rows(s / "output/strong_signals.csv")) == current, "Strong signals")
    require(ids(rows(s / "output/additional_signals.csv")) == current-old, "Added flags")
    inventory = rows(g / "results/inventory.csv")
    targets = current | {TARGET}
    require(ids(inventory) == ids(rows(s / "validation/validation_targets.csv")) == targets, "Inventory")
    counts = (sum(bool(a["hip"]) for a in inventory),
              sum(int(a["ground_dates"]) > 0 for a in inventory),
              sum(int(a["dates_with_numeric_rv"]) > 0 for a in inventory))
    require(counts == (7, 25, 18), "Archive match counts")
    require({x["source_id"] for x in explorer if x.get("archive")} == targets, "Explorer inventory")
    hip = rows(g / "results/hipparcos.csv")
    require(ids(hip) == {a["source_id"] for a in inventory if a["hip"]}, "Hipparcos identifiers")
    for h in hip:
        require(h["file"] == f"H{int(h['hip']):06d}.d" and (g / "raw" / h["file"]).is_file(),
                "Hipparcos intermediate-data file")
    spectra = json.loads((d / "queries/spectra.json").read_text())
    require(Counter(a["group"] for a in spectra) ==
            {"tau": 10, "stkm": 4, "template": 7, "optical": 7}, "Spectral groups")
    require(len({a["file"] for a in spectra}) == 28 and
            all(a["url"].startswith("https://") and re.fullmatch("[0-9a-f]{64}", a["sha256"])
                and int(a["size"]) > 0 for a in spectra), "Spectrum download manifest")
    init = json.loads((d / "raw/inits.json").read_text())
    al = rows(d / "raw/al.csv")
    keys = {a["sid"] for a in init.values()}
    require(set(init) == set(NAMES) and len(keys) == 6 and keys <= targets, "Shortlist")
    require(len(al) == len({v["transit_id"] for v in al}) == 599, "Validation transits")
    require({v["source_id"] for v in al} == keys, "Validation IDs")
    single = rows(d / "raw/rv.csv")
    valid = [x for x in single if x["rv_validity_flag"] == "True" and x["rv_assumed_sb2"] == "False"]
    pairs = rows(d / "raw/sb2.csv")
    require(len(single) == len({x["transit_id"] for x in single}) == 244 and
            len(valid) == 236 and {x["source_id"] for x in single} <= keys, "Single RV epochs")
    require(len(pairs) == len({x["transit_id"] for x in pairs}) == 67 and
            {x["source_id"] for x in pairs} == {init["long"]["sid"]}, "Double RV epochs")
    predictions = {x["source_id"]: x["archive"]["prediction"] for x in explorer
                   if "prediction" in x.get("archive", {})}
    require(set(predictions) == keys, "Explorer follow-up selection")
    raw = rows(r / "blind.csv")
    summaries = {a["target"]: a for a in rows(r / "blind_summary.csv")}
    n_ok = n_win = 0
    for k, name in NAMES.items():
        all_folds = [a for a in raw if a["target"] == k]
        require(len(all_folds) == 5 and {int(a["fold"]) for a in all_folds} == set(range(5)), name)
        require(sum(int(a["n_test"]) for a in all_folds) ==
                sum(v["source_id"] == init[k]["sid"] for v in al), f"{name} coverage")
        good = [a for a in all_folds if a["k2_ok"] == a["k3_ok"] == "True"]
        period = init[k]["model"]["elements"][2][0]
        near = [a for a in good if abs(float(a["chosen"]) / period - 1) < .05]
        wins = sum(float(a["Q3"]) < float(a["Q2"]) for a in near)
        ratio = sum(float(a["Q3"]) for a in good) / sum(float(a["Q2"]) for a in good)
        summary = summaries[name]
        require(math.isclose(float(summary["trial"]), period, rel_tol=1e-9), name)
        require(math.isclose(float(summary["aggregate"]), ratio, rel_tol=1e-9) and ratio > 1, name)
        require((len(good), len(near), wins) ==
                tuple(int(summary[c]) for c in ["converged", "near_converged", "near_wins"]), name)
        annotated = predictions[init[k]["sid"]]
        require((annotated["valid"], annotated["near"], annotated["better"]) ==
                (len(good), len(near), wins) and math.isclose(annotated["ratio"], ratio),
                f"Explorer predictions for {name}")
        n_ok += len(good)
        n_win += wins
    require((len(raw), n_ok, n_win) == (30, 27, 2), "Fold totals")
    joint = rows(r / "pi/joint.csv")
    require(len(joint) == 30 and sum(a["base_ok"] == a["extra_ok"] == "True"
            for a in joint) == 23, "Joint convergence")
    for a in joint:
        gain = sum(float(a[x]) for x in ("AL_gain", "hip_gain", "GaiaRV_gain", "ground_gain"))
        require(math.isclose(gain - 9*math.log(int(a["n"])), float(a["delta_BIC"]), abs_tol=1e-7),
                "Joint BIC mismatch")
    lines = rows(r / "tau_lines.csv")
    visits = {a["mjd"] for a in lines}
    hits = {j for j in visits if min(float(x["gain3_min"]) for x in lines if x["mjd"] == j) > 2}
    require(len(lines) == 20 and len(visits) == 10 and hits ==
            {"57682", "58007", "58036", "58499", "58744"}, "APOGEE visit selection")
    cal = rows(r / "paired.csv")
    require(len(set(x["date_16UTC"] for x in cal)) == len(cal) == 10, "Forecast dates")
    require(min(float(x["min_split"]) for x in cal) > 3.66, "Forecast separation")
    s41 = next(x for x in rows(root / "field-test/results/scores.csv")
               if x["selection"] == "best" and x["mode"] == "field")
    require(int(s41["wins"]) == 4 and int(s41["n"]) == 116 and
            round(100*(1-float(s41["rms22"])/float(s41["rms3"])),1) == 12.8, "41-day score")
    print("Verified 1,102 systems, 47 flags, 48 archive checks, 30 prediction tests, "
          "30 joint fits and the ten-date forecast.", flush=True)


def replay(names):
    # Run in a clean scratch tree with exactly the files named in the manifest.
    with tempfile.TemporaryDirectory(prefix="k2a0-replay-") as tmp:
        root = Path(tmp)
        for name in names:
            dst = root / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(HERE / name, dst)
        env = os.environ.copy()
        env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                   MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
        env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH","")
        def run(cwd, *cmd):
            print("Running", cwd.relative_to(root), *cmd, flush=True)
            subprocess.run(cmd, check=True, cwd=cwd, env=env)
        def scripts(cwd, *programs):
            for prog in programs:
                run(cwd, sys.executable, prog + ".py")
        s = root / "survey"
        g = s / "validation/ground"
        d = g / "deep"
        scripts(s / "legacy", "audit")
        scripts(s, "src/summarize", "src/explorer", "src/report", "src/audit")
        if shutil.which("node"):
            run(s, "node", "logs/explorer-check.js")
        run(root / "field-test", "bash", "run.sh", "--check")
        scripts(s / "validation", "targets")
        scripts(g, "src/positions", "src/hip", "src/test_orbits", "src/robustness", "src/inventory")
        scripts(d, "src/verify", "src/prepare", "src/binary", "src/external", "src/cadence",
                "src/paired", "src/checks")
        check(root)
        for filename, columns in {
            "binary.csv": ["slope_kms_yr", "jackknife_se", "heldout_day_rms"],
            "rv_checks.csv": ["dBIC", "K", "rms0", "rms1"],
            "paired.csv": ["date_16UTC", "min_split"],
            "cadence_stress.csv": ["offset_slope", "one_day_worst"],
        }.items():
            data = Path("survey/validation/ground/deep/results") / filename
            expected, got = rows(HERE / data), rows(root / data)
            require(len(expected) == len(got), filename)
            for a,b in zip(expected,got):
                for key in columns:
                    if a[key] != b[key]:
                        require(math.isclose(float(a[key]),float(b[key]),rel_tol=1e-5,abs_tol=1e-6),
                                f"{filename} {key}")
        print("Offline replay passed. No archived products were overwritten.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="Recompute summaries and numerical checks in a temporary directory")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O to enable numerical assertions.")
    inventory = files()
    check(HERE)
    if args.replay:
        replay(inventory)
