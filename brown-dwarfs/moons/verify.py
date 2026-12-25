"""Reconcile the published tables. Optionally check raw inputs and a second run."""
import argparse
import csv
import hashlib
import json
import platform
import re
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import numpy as np

from download import ROOT, batches, check, digest
from explorer import keyed, payload, read
from followup import DENIS, WIDE
from physical import MASSES, PERIODS
from search import reflex


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def compare(baseline, out, labels=False):
    """Allow label changes only when requested. Match every other cell exactly."""
    for ext in ("csv", "json"):
        names = lambda base: {p.name for p in base.glob("*." + ext) if p.name != "validation.json"}
        delta = names(baseline) ^ names(out)
        require(not delta, f"Output set differs: {sorted(delta)}")
    for p in baseline.glob("*.json"):
        if p.name != "validation.json":
            require(
                json.loads(p.read_text()) == json.loads((out / p.name).read_text()),
                f"Review {p.name}",
            )
    files = {}
    for p in sorted(baseline.glob("*.csv")):
        new = out / p.name
        require(new.exists(), f"Missing {new}")
        if new.read_bytes() == p.read_bytes():
            files[p.name] = "identical"
            continue
        with p.open(newline="") as f, new.open(newline="") as g:
            oldrows = csv.DictReader(f)
            newrows = csv.DictReader(g)
            require(oldrows.fieldnames == newrows.fieldnames, f"Changed schema in {p.name}")
            from itertools import zip_longest

            for i, (u, v) in enumerate(zip_longest(oldrows, newrows), 2):
                require(u is not None and v is not None, f"Changed table size in {p.name}")
                for k in u:
                    if k == "name" and labels:
                        continue
                    if u[k] != v[k]:
                        raise ValueError(f"{p.name} row {i}, {k}, {u[k]} -> {v[k]}")
        files[p.name] = "identical values except permitted labels/formatting"
    return files


def provenance(out, raw=None):
    entries = []
    for p in sorted(out.glob("*provenance.json")):
        group = json.loads(p.read_text())
        for row in group:
            require(re.fullmatch("[a-f0-9]{64}", row["sha256"]), f"Invalid checksum in {p}")
            require(row["url"].startswith("https://"), f"Missing URL in {p}")
            require(row["rows"] >= 0, f"Negative row count in {p}")
            if raw:
                f = raw / row["name"]
                require(f.exists() and digest(f) == row["sha256"], f"Check {f}")
                if row.get("md5"):
                    require(
                        hashlib.md5(f.read_bytes()).hexdigest() == row["md5"],
                        f"Zenodo checksum for {f}",
                    )
                    with f.open(newline="") as file:
                        n = sum(1 for record in csv.DictReader(file, strict=True))
                else:
                    n, _ = check(f)
                require(n == row["rows"], f"Wrong row count in {f}")
            entries.append(row)
    require(len({r["name"] for r in entries}) == len(entries), "Duplicated input manifest entry")
    require(len(entries) > 50, "Incomplete archive manifest")
    return len(entries), sum(r["rows"] for r in entries)


def audit_extra(out, targets):
    """Each independent addition has its own data and null maxima."""
    frozen = set(targets)
    extras = {}
    for label, parent, n, unique in [
        ("near", 13339, 284, 4),
        ("xp", 2816, 646, 5),
        ("ucs", 3890, 262, 11),
    ]:
        report = json.loads((out / f"{label}_summary.json").read_text())
        require(
            report["parent_sources"] == parent and report["candidate_sources"] == n, "Archive size"
        )
        require(report["disposition"]["additional"] == unique, "Number of additional components")
        pairs = read(out, label + "_pairs")
        added = {
            r["source_id"]
            for r in pairs
            if r["primary_choice"] == "True" and r["status"] == "additional"
        }
        require(len(added) == unique and not added & frozen, "Repeated supplementary source")
        if label == "ucs":
            require(
                set(keyed(out, "spectra")) == frozen and len(frozen) == 124, "XP source linkage"
            )
            audited = {r["source_id"] for r in pairs if r["status"] == "companion audit"}
            require(len(audited) == 1 and not audited & (added | frozen), "Duplicate of G 124-62")
            added.update(audited)
            require(
                added == keyed(ROOT, "sheet_hosts").keys() == keyed(out, "ucs_spectra").keys(),
                "Literature ledger",
            )
            ledger = read(out, "ucs_screen")
            require(
                len(ledger) == 263 and len({r["ucs_name"] for r in ledger}) == 262,
                "Sheet counterpart search",
            )
            require(
                {r["source_id"] for r in ledger if r["status"] in {"additional", "companion audit"}}
                == added,
                "Selected literature IDs",
            )
            require(
                all(
                    r["pair_check"] == "consistent" and r["source_id"] != r["companion_id"]
                    for r in pairs
                    if r["status"] == "additional"
                ),
                "Pair verification",
            )
        require(len(pairs) == {"near": 21, "xp": 24, "ucs": 12}[label], "Matching ledger")
        frozen.update(added)
        visits = keyed(out, label + "_visits")
        require(set(visits) == added, "Missing time-series entry")
        used = {s for s in added if visits[s]["state"] == "search"}
        require(report["n_new_series"] == len(used), "Search count")
        require(
            report["n_new_visits"] == sum(int(visits[s]["visits"]) for s in used), "Extra visits"
        )
        for mode in ("open", "limited"):
            tests = keyed(out, label + "_search", test=mode)
            require(tests.keys() == used, "Supplementary grid search")
            for r in tests.values():
                require(1 <= float(r["grid_day"]) <= 300 and r["n_null"] == "9999", "Trial range")
                for k in ("wild", "gaussian"):
                    require(
                        0.0001 <= float(r[k + "_fap"]) <= float(r[k + "_additional"]) <= 1,
                        "False alarm hierarchy",
                    )
                if mode == "limited":
                    mass = float(r["assumed_host_mj"])
                    bound = reflex(
                        float(r["grid_day"]), min(0.3 * mass, 13.0), mass, float(r["parallax_mas"])
                    )
                    expected = min(float(r["free_alpha_mas"]), bound)
                    np.testing.assert_allclose(float(r["alpha_mas"]), expected, rtol=1.0e-8)
        grid = read(out, label + "_population")
        require(
            len(grid) == 72 * len(used) and {r["source_id"] for r in grid} == used, "Recovery grid"
        )
        for r in grid:
            require(int(r["n"]) == 256, "Wrong number of injections")
            if r["within_cap"] == "True":
                require(
                    abs(int(r["capped_correct"]) / 256 - float(r["capped_fraction"])) < 1.0e-8,
                    "Wrong recovery probability",
                )
            else:
                require(
                    not r["capped_correct"] and not r["capped_fraction"],
                    "Recovery reported outside ceiling",
                )
        extras[label] = dict(
            searched=len(used),
            transits=report["n_new_visits"],
            ccd=sum(int(visits[s]["ccd"]) for s in used),
            injection_cells=len(grid),
        )
    require(len(frozen) == 136, "Incomplete source list")
    xp = read(out, "xp_screen")
    require(len(xp) == 2816 and sum(r["state"] == "selected" for r in xp) == 646, "XP cuts")
    require(sum(r["paired"] == "True" for r in xp) == 23, "XP pair totals")
    return extras


def global_search(out):
    summary = json.loads((out / "combined.json").read_text())
    allrows = keyed(out, "combined")
    require(len(allrows) == len(read(out, "combined")) == summary["sources"] == 99, "Full search")
    require(sum(int(x["ccd"]) for x in allrows.values()) == summary["ccd"] == 55151, "Total CCD")
    require(
        sum(int(x["visits"]) for x in allrows.values()) == summary["transits"] == 6344,
        "Total transits",
    )
    require(
        summary["counts"] == {"open": 99, "limited": 93} and summary["n_systems"] == 86, "Families"
    )
    for mode in ["open", "limited"]:
        cells = keyed(out, "survey" if mode == "open" else "constrained_all")
        for tag in ("near", "xp", "ucs"):
            cells.update(keyed(out, tag + "_search", test=mode))
        used = {sid for sid, r in allrows.items() if r.get(mode + "_score")}
        require(set(cells) == used and len(used) == summary["counts"][mode], "Bad source list")
        for sid, r in cells.items():
            g = allrows[sid]
            require(
                g["name"] == r["name"] and g[mode + "_day"] == r["grid_day"], "Identifier mismatch"
            )
            require(g[mode + "_score"] == r.get("grid_score", r.get("score")), "Grid disagreement")
            for law in ("wild", "gaussian"):
                require(r[law + "_fap"] == g[mode + "_" + law + "_source"], "Source FAP changed")
                q = float(g[mode + "_" + law + "_all"])
                rank = float(g[mode + "_" + law + "_rank_all"])
                require(float(r[law + "_fap"]) <= rank <= 1, "Bad min-p correction")
                p = float(r.get(law + "_all", r.get(law + "_additional")))
                require(
                    p <= q <= 1.0 and abs(round(q * 10000) - q * 10000) < 1.0e-7,
                    "Incorrect global tail",
                )
    for label in ("combined_longer", "one_cycle"):
        rows = read(out, label)
        require(len(rows) == sum(summary["counts"].values()), "Long-period sample changed")
        for mode, field in (("open", "open_score"), ("capped", "limited_score")):
            tests = keyed(out, label, test=mode)
            require(
                tests.keys() == {sid for sid, r in allrows.items() if r[field]},
                "Incomplete long-period search",
            )
            for sid, r in tests.items():
                require(
                    300.0 - 1e-7 <= float(r["grid_day"]) <= float(r["upper_d"]) + 1.0e-5,
                    "Out-of-range long period",
                )
                require(int(r["n_null"]) == summary["n_null"], "Wrong long simulation count")
                for law in ("wild", "gaussian"):
                    require(
                        0.0001 <= float(r[law + "_fap"]) <= float(r[law + "_all"]) <= 1,
                        "Global long FAP",
                    )
                if mode == "capped":
                    mass = float(allrows[sid]["host_mj"])
                    bound = reflex(
                        float(r["grid_day"]),
                        min(13.0, 0.30 * mass),
                        mass,
                        float(allrows[sid]["parallax_mas"]),
                    )
                    np.testing.assert_allclose(
                        float(r["alpha_mas"]), min(float(r["free_alpha_mas"]), bound), rtol=2.0e-8
                    )
    limited = {sid for sid, r in allrows.items() if r["limited_day"]}
    cells = read(out, "combined_recovery")
    require(
        len(cells) == 72 * len(limited) + 18 and {r["source_id"] for r in cells} == limited,
        "Global injection grid",
    )
    grouped = {}
    keys = set()
    for r in cells:
        sid = r["source_id"]
        key = (r["noise"], r["period_d"], r["moon_mj"])
        require((sid, key) not in keys, "Duplicate population cell")
        keys.add((sid, key))
        cap = min(13.0, float(r["host_mj"]) * 0.3)
        require(
            (float(r["moon_mj"]) <= cap) == (r["within_cap"] == "True"), "Wrong injection ceiling"
        )
        require(
            int(r["n"]) == 256 and r["host_mj"] == allrows[sid]["host_mj"], "Aligned sensitivity"
        )
        if r["within_cap"] == "True":
            require(
                abs(int(r["capped_correct"]) / 256 - float(r["capped_fraction"])) < 1e-8,
                "Bad injection count",
            )
            grouped.setdefault(key, []).append(int(r["capped_correct"]))
        else:
            require(not r["capped_fraction"], "Trial beyond limited search")
    for r in read(out, "combined_sensitivity"):
        vals = grouped.pop((r["noise"], r["period_d"], r["moon_mj"]))
        require(
            len(vals) == int(r["targets"]) == int(r["trials"]) // 256
            and sum(vals) == int(r["recovered"]),
            "Sensitivity roll-up",
        )
        require(sum(x >= 128 for x in vals) == int(r["above_half"]), "Sensitivity coverage")
    require(not grouped, "Unreported injection results")
    return summary


def memberships(out):
    members = keyed(out, "companions")
    group = keyed(out, "combined")
    require(len(members) == len(read(out, "companions")) == 136, "Full observing list")
    require(
        len(set(members) | {r["companion_id"] for r in members.values()}) == 240, "Reference IDs"
    )
    require(
        set(group) == {s for s, m in members.items() if m["state"] == "search"},
        "Observing list coverage",
    )
    pairset = set()
    for sid, obs in group.items():
        row = members[sid]
        require(
            row["source_id"] != row["companion_id"] and float(row["sep_arcsec"]) > 0,
            "Distinct sources",
        )
        require(
            row["name"] == obs["name"] and row["companion_id"] == obs["companion_id"],
            "Cross-identification",
        )
        require(
            row["grouped_fap"] == obs["limited_wild_all"]
            and row["gaussian_fap"] == obs["limited_gaussian_all"],
            "Ledger search results",
        )
        require(
            (row["formal_pair"] == "True") == bool(row["resolved_pair"]), "Catalogue designation"
        )
        require(
            (row["clean_single"] == "True")
            == ((row["unreliable"] == "false") and row["choice"] == "single"),
            "Selection flags",
        )
        if row["resolved_pair"]:
            pairset.add(tuple(sorted((sid, row["companion_id"]))))
    require(len(pairset) == 18, "Count unique formal pairs")
    refs = read(out, "ucs_citations")
    require(len(refs) > 1000 and all(r["ads"] for r in refs), "Literature citation coverage")
    tests = read(out, "subsets")
    for cut, count in (("formal_pair", [27, 24]), ("clean_single", [70, 67])):
        for mode, num in zip(["open", "limited"], count):
            used = [r for r in tests if r["subset"] == cut and r["test"] == mode]
            require(len(used) == num and all(int(r["count"]) == num for r in used), "Subset size")
            require(
                {r["source_id"] for r in used}
                == {s for s in group if members[s][cut] == "True" and group[s][mode + "_day"]},
                "Subset membership",
            )
            for r in used:
                match = group[r["source_id"]]
                for law in ("wild", "gaussian"):
                    require(
                        r[law + "_source"] == match[mode + "_" + law + "_source"],
                        "Subset significance mismatch",
                    )
                    require(
                        float(r[law + "_source"])
                        <= float(r[law + "_subset"])
                        <= float(match[mode + "_" + law + "_all"]),
                        "Subset tails",
                    )
    variants = read(out, "mass_scenarios")
    require(len(variants) == 5 * 93, "All mass assumptions")
    for sid, obs in group.items():
        rows = [r for r in variants if r["source_id"] == sid]
        if not obs["limited_day"]:
            require(not rows, "Unexpected companion scale")
            continue
        profiles = {r["scenario"]: r for r in rows}
        require(len(profiles) == 5, "Missing mass scenarios")
        s = [
            float(profiles[k]["score"])
            for k in ("one percent", "ten percent", "adopted", "envelope")
        ]
        require(all(i <= j for i, j in zip(s, s[1:])), "Non-nested mass ceiling")
        a = profiles["adopted"]
        require(
            a["grid_day"] == obs["limited_day"] and a["score"] == obs["limited_score"],
            "Changed nominal maximum",
        )
        for law in ("wild", "gaussian"):
            for k in ["_source", "_all", "_rank_all"]:
                require(a[law + k] == obs["limited_" + law + k], "Changed trial calibration")
            for row in rows:
                require(
                    float(row[law + "_source"])
                    <= float(row[law + "_rank_all"])
                    <= float(row[law + "_rank_pool"])
                    <= 1,
                    "Rank probabilities",
                )
        for row in rows:
            cap = float(row["cap_mj"])
            bound = reflex(
                float(row["grid_day"]), cap, float(row["host_mj"]), float(obs["parallax_mas"])
            )
            np.testing.assert_allclose(
                float(row["axis_mas"]), min(bound, float(row["free_mas"])), rtol=1.0e-7
            )
    return dict(
        targets=len(members),
        distinct_members=240,
        formal_pairs=len(pairset),
        subset_rows=len(tests),
        sensitivity_rows=len(read(out, "combined_recovery")),
        mass_tests=len(variants),
    )


def validate_pool(rows, summary, expected):
    from collections import defaultdict

    from long_sensitivity import WINDOWS

    groups = defaultdict(list)
    for r in rows:
        groups[r["source_id"]].append(r)
    require(
        summary["draws"] == 9999
        and summary["n_sources"] == len(expected)
        and summary["n_windows"] == 3
        and set(groups) == set(expected),
        "Pooled cohort",
    )
    for law in ("wild", "gaussian"):
        for w in WINDOWS:
            require(
                summary[law + "_union_99"] >= summary[law + "_" + w.replace(" ", "_") + "_99"] > 0,
                "Pooled critical value",
            )
    for sid, entries in groups.items():
        require([r["window"] for r in entries] == list(WINDOWS), "Window order")
        high = max(float(r["score"]) for r in entries)
        for r in entries:
            require(int(r["n_null"]) == 9999 and float(r["score"]) >= 0.0, "Simulation count")
            if r["winner"] == "True":
                require(abs(float(r["score"]) - high) < 1.0e-7, "Max score selection")
            else:
                require(float(r["score"]) <= high and not r["wild_rank_union"], "Missing rank mask")
            for law in ("wild", "gaussian"):
                source = float(r[law + "_source"])
                pooled = float(r[law + "_union"])
                require(
                    0.0001 <= source <= float(r[law + "_source_union"]) <= pooled <= 1,
                    "Pooled period search",
                )
                require(
                    source <= float(r[law + "_window"]) <= pooled
                    and source <= float(r[law + "_rank_window"]) <= 1,
                    "Single-window tails",
                )
                if r["winner"] == "True":
                    require(
                        float(r[law + "_source_union"]) <= float(r[law + "_rank_union"]) <= 1,
                        "Pooled rank correction",
                    )
            h = float(r["host_mj"])
            cap = min(0.3 * h, 13.0)
            require(abs(float(r["cap_mj"]) - cap) < 1.0e-6, "Unexpected cap")
            p = float(r["grid_day"])
            par = float(r["parallax_mas"])
            require(0 <= float(r["dark_mj"]) <= cap + 1.0e-6, "Grid mass limit")
            np.testing.assert_allclose(
                reflex(p, float(r["dark_mj"]), h, par),
                float(r["axis_mas"]),
                rtol=1.0e-7,
                atol=1.0e-8,
            )
        require(sum(r["winner"] == "True" for r in entries) == 1, "Best window must be unique")
    return sum(
        1
        for s in groups.values()
        if any(max(float(r["wild_union"]), float(r["gaussian_union"])) < 0.01 for r in s)
    )


def check_windows(out):
    from collections import defaultdict

    from long_sensitivity import TRIAL_MASSES, TRIAL_PERIODS
    from physical import wilson

    summary = json.loads((out / "windows.json").read_text())
    rows = read(out, "windows")
    original = keyed(out, "optimal_residuals")
    longer = keyed(out, "combined_longer", test="capped")
    cycle = keyed(out, "one_cycle", test="capped")
    both = validate_pool(rows, summary, original)
    upper = {}
    for r in rows:
        sid = r["source_id"]
        window = r["window"]
        baseline = original[sid]
        require(
            r["n"] == baseline["visits"] and r["nuisance_d"] == baseline["nuisance_period"],
            "Different baseline",
        )
        require(
            float(r["low"]) - 1.0e-7 <= float(r["grid_day"]) <= float(r["high"]) + 1.0e-7,
            "Grid bounds",
        )
        if window == "short":
            require(
                all(
                    r[k] == baseline[k]
                    for k in ("score", "grid_day", "axis_mas", "wild_source", "gaussian_source")
                ),
                "Reproduced short search",
            )
            for law in ("wild", "gaussian"):
                require(r[law + "_window"] == baseline[law + "_all"], "Short maximum statistic")
        else:
            old = (longer if window == "two cycles" else cycle)[sid]
            require(
                float(r["score"]) + 1.0e-7 >= float(old["score"])
                and r["grid_count"] == old["n_grid"],
                "Nested long fits",
            )
            if window == "two cycles":
                upper[sid] = float(r["high"])
    expected = {
        (sid, law, p, m)
        for sid, base in original.items()
        for law in ("wild", "gaussian")
        for p in TRIAL_PERIODS
        if p <= upper[sid]
        for m in TRIAL_MASSES
        if m <= float(base["cap_mj"])
    }
    totals = defaultdict(list)
    trials = read(out, "long_recovery")
    for r in trials:
        sid = r["source_id"]
        period, mass = float(r["period_d"]), float(r["moon_mj"])
        key = (sid, r["noise"], period, mass)
        require(key in expected, "Unexpected or duplicated injection")
        expected.remove(key)
        n = int(r["n"])
        k = int(r["correct"])
        require(
            n == 256 and 0 <= int(r["correct_higher_threshold"]) <= k <= int(r["hits"]) <= n,
            "Long recovery count",
        )
        require(0 <= int(r["within_ten_pct"]) <= int(r["hits"]), "Period tolerance")
        lo, hi = wilson(k, n)
        ref = reflex(period, mass, float(r["host_mj"]), float(original[sid]["parallax_mas"]))
        np.testing.assert_allclose(
            [ref, k / n, lo, hi],
            [float(r[x]) for x in ("axis_mas", "fraction", "lo95", "hi95")],
            rtol=1.0e-7,
            atol=1.0e-9,
        )
        totals[key[1:]].append(r)
    require(not expected, "Missing injection")
    for r in read(out, "long_sensitivity"):
        sub = totals.pop((r["noise"], float(r["period_d"]), float(r["moon_mj"])))
        require(len(sub) == int(r["sources"]) and len(sub) * 256 == int(r["trials"]), "Pooled size")
        for metric in ("correct", "within_ten_pct", "correct_higher_threshold"):
            require(sum(int(s[metric]) for s in sub) == int(r[metric]), "Pooled recovery")
        a = np.array([float(s["fraction"]) for s in sub])
        np.testing.assert_allclose(
            [np.mean(a), np.median(a), np.max(a), sum(a >= 0.5), sum(a >= 0.9)],
            [
                float(r[x])
                for x in ("fraction", "median_fraction", "best_fraction", "above_half", "above_90")
            ],
            rtol=1.0e-7,
            atol=1.0e-8,
        )
    require(not totals, "Incomplete sensitivity summary")
    return dict(
        windows=len(rows),
        jointly_significant=both,
        long_cells=len(trials),
        injections=len(trials) * 256,
    )


def check_additional(out):
    from collections import defaultdict

    from additional import batches

    manifest = json.loads((out / "additional_provenance.json").read_text())
    all_inputs = {k for group in batches().values() for k in group}
    require(
        len(manifest) == 6 + len(batches()) and not any(row["missing_ids"] for row in manifest),
        "Additional downloads",
    )
    raw = keyed(out, "additional_sources")
    summary = json.loads((out / "additional.json").read_text())
    previous = read(out, "companions")
    known = {r[k] for r in previous for k in ("source_id", "companion_id")}
    require(not known.intersection(all_inputs) and len(all_inputs) == 82, "Pair extension overlap")
    pairs = defaultdict(list)
    for r in read(out, "additional_links"):
        pairs[r["source_id"]].append(r)
    require(len(raw) == 52 and set(pairs) == set(raw), "Additional sample size")
    for k, r in raw.items():
        chosen = [row for row in pairs[k] if row["selected"] == "True"]
        require(
            len(chosen) == 1
            and r["companion_id"] == chosen[0]["companion_id"]
            and {k, r["companion_id"]} <= all_inputs,
            "Reference identification",
        )
        if r["sample"] == "photometric":
            require(
                float(r["abs_g"]) > 16 and float(r["parallax_mas"]) > 10, "Absolute magnitude cut"
            )
        else:
            require(
                "MROnly" in r["flags"] and float(r["nominal_only_solar"]) < 0.080,
                "Mass-ratio control flag",
            )
        d = int(r["visits"])
        conditions = (
            r["pair_check"] == "consistent"
            and d >= 20
            and int(r["blocks7"]) >= 12
            and float(r["span_days"] or 0.0) >= 900.0
        )
        require((r["state"] == "search") == conditions, "Supplementary visit cut")
        if conditions:
            require(
                4 * d <= int(r["ccd"]) <= 9 * d and d <= int(r["raw_transits"]),
                "Supplementary CCD count",
            )
    results = {}
    sub = set()
    fit = {}
    for state, stem, size in [
        ("photometric", "additional", 42),
        ("mass-ratio control", "additional_controls", 10),
    ]:
        candidates = [r for r in raw.values() if r["sample"] == state]
        sample = [r for r in candidates if r["state"] == "search"]
        ids = {r["source_id"] for r in sample}
        require(
            len(candidates) == size
            and len(ids) == summary[state]["components"]
            and sum(int(r["visits"]) for r in sample) == summary[state]["visits"]
            and sum(int(r["ccd"]) for r in sample) == summary[state]["ccd"]
            and len({r["group_id"] for r in sample}) == summary[state]["systems"],
            "Supplementary counts",
        )
        if not ids:
            results[stem] = dict(hosts=0, both=0)
            continue
        tests = read(out, stem)
        results[stem] = dict(hosts=len(ids), both=validate_pool(tests, summary[stem], ids))
        for r in tests:
            sid = r["source_id"]
            require(
                r["companion_id"] == raw[sid]["companion_id"]
                and r["n"] == raw[sid]["visits"]
                and float(r["host_mj"]) == 50.0,
                "Supplementary visits and mass",
            )
            require(
                int(r["matched"]) <= min(int(r["n"]), int(r["reference_visits"])),
                "Matched supplementary times",
            )
            if stem == "additional":
                fit[sid, r["window"]] = r
        if stem == "additional":
            sub = ids
    main = read(out, "windows")
    fit.update({(r["source_id"], r["window"]): r for r in main})
    union = read(out, "expanded")
    expected = {r["source_id"] for r in main} | sub
    results["expanded"] = dict(
        hosts=len(expected), both=validate_pool(union, summary["expanded"], expected)
    )
    for r in union:
        first = fit[r["source_id"], r["window"]]
        require(
            all(
                r[k] == first[k]
                for k in ["score", "grid_day", "axis_mas", "wild_source", "gaussian_source"]
            ),
            "Merged trial inputs",
        )
        for law in ("wild", "gaussian"):
            require(
                float(first[law + "_union"]) <= float(r[law + "_union"]), "Merged trial correction"
            )
    return results


def check_shapes(out):
    from collections import defaultdict

    from eccentric import SHAPES

    rows = read(out, "shapes")
    grid = read(out, "shape_grid")
    cuts = json.loads((out / "shapes.json").read_text())
    circular = json.loads((out / "windows.json").read_text())
    census = keyed(out, "companions")
    window = {(r["source_id"], r["window"]): r for r in read(out, "windows")}
    pre = keyed(out, "eccentric")
    limited = set(keyed(out, "optimal_residuals"))
    n = validate_pool(rows, cuts, limited)
    require(
        cuts["templates"] == len(SHAPES)
        and cuts["total_grid_points"] == sum(int(r["grid_size"]) for r in grid),
        "Total trials",
    )
    groups = defaultdict(list)
    for r in grid:
        groups[r["source_id"], r["window"]].append(r)
    require(set(groups) == set(window), "Incomplete eccentric windows")
    by_key = {(r["source_id"], r["window"]): r for r in rows}
    for key, entries in groups.items():
        sid, w = key
        best = by_key[key]
        original = window[key]
        require(
            [(float(r["ecc"]), float(r["phase"])) for r in entries] == SHAPES,
            "Eccentric shape ordering",
        )
        require(
            all(
                entries[0][k] == original[k]
                for k in ["grid_day", "axis_mas", "score", "nuisance_d"]
            ),
            "Circular shape control",
        )
        require(any(all(r[k] == best[k] for k in r) for r in entries), "Missing winning shape")
        require(float(best["score"]) == max(float(r["score"]) for r in entries), "Shape maximum")
        if w == "short" and sid in pre:
            require(
                all(
                    best[k] == pre[sid][k]
                    for k in (
                        "grid_day",
                        "ecc",
                        "phase",
                        "axis_mas",
                        "score",
                        "wild_source",
                        "gaussian_source",
                    )
                ),
                "Earlier eccentric search",
            )
        for r in entries:
            h, p, m, scale, plx = [
                float(r[k]) for k in ("host_mj", "grid_day", "dark_mj", "axis_mas", "parallax_mas")
            ]
            require(
                r["formal_pair"] == census[sid]["formal_pair"]
                and r["grid_size"] == original["grid_count"],
                "Host selection",
            )
            require(
                0 <= m <= min(0.3 * h, 13.0) + 1.0e-6
                and float(original["low"]) - 1.0e-6 <= p <= float(original["high"]) + 1.0e-6,
                "Physical range",
            )
            coeff = np.array([float(r[k]) for k in "AFBG"]).reshape(2, 2)
            np.testing.assert_allclose(
                [np.linalg.norm(coeff, 2), reflex(p, m, h, plx)],
                [scale, scale],
                rtol=2.0e-7,
                atol=1.0e-7,
            )
        for law in ("wild", "gaussian"):
            require(
                entries[0][law + "_fixed_shape"] == original[law + "_source"]
                and float(best[law + "_fixed_shape"]) <= float(best[law + "_source"]),
                "Shape multiplicity",
            )
            require(
                cuts[law + "_union_99"] >= circular[law + "_union_99"] - 1.0e-9,
                "Eccentric thresholds",
            )
    info = dict(
        hosts=len(limited),
        grid_rows=len(grid),
        total_fits=cuts["total_grid_points"],
        both_below_1pct=n,
    )
    for tag, sub in [
        ("formal", {k for k in limited if census[k]["formal_pair"] == "True"}),
        ("bench", {k for k in limited if census[k]["tier"] == "benchmark"}),
    ]:
        saved = read(out, "shapes_" + tag)
        info[tag + "_both"] = validate_pool(saved, cuts[tag], sub)
        for r in saved:
            previous = by_key[r["source_id"], r["window"]]
            require(
                all(
                    r[k] == previous[k]
                    for k in ("score", "wild_source_union", "gaussian_source_union")
                ),
                "Subset comparison",
            )
            for law in ("wild", "gaussian"):
                require(
                    float(r[law + "_union"]) <= float(previous[law + "_union"]),
                    "Nested shape samples",
                )
                if tag == "bench" and r["window"] == "short":
                    require(
                        r[law + "_window"] == pre[r["source_id"]][law + "_bench"],
                        "Independent benchmark recovery",
                    )
    return info


def check_eccentric(out):
    from eccentric import SHAPES, SUPPLEMENT

    grid = read(out, "eccentric_grid")
    targets = keyed(out, "eccentric")
    original = keyed(out, "optimal")
    require(
        len(grid) == 130
        and len(targets) == 10
        and set(targets)
        == ({k for k, r in original.items() if r["tier"] == "benchmark"} | set(SUPPLEMENT)),
        "Eccentric sample",
    )
    for sid, best in targets.items():
        fits = [r for r in grid if r["source_id"] == sid]
        require([(float(r["ecc"]), float(r["phase"])) for r in fits] == SHAPES, "Shape coverage")
        first = fits[0]
        for k in ("grid_day", "score", "axis_mas"):
            require(first[k] == original[sid][k], "Eccentric circular control")
        require(float(best["score"]) == max(float(r["score"]) for r in fits), "Best eccentric fit")
        for r in fits:
            m = np.array([float(r[x]) for x in ("A", "F", "B", "G")]).reshape(2, 2)
            np.testing.assert_allclose(
                np.linalg.norm(m, ord=2), float(r["axis_mas"]), rtol=1.0e-7, atol=1.0e-8
            )
            require(
                float(r["axis_mas"]) <= float(r["limit_mas"]) + 1.0e-7 and int(r["n_null"]) == 9999,
                "Eccentric scale",
            )
        for law in ("wild", "gaussian"):
            require(
                first[law + "_fixed_shape"] == original[sid][law + "_source"],
                "Circular calibration",
            )
            p = float(best[law + "_source"])
            require(
                0 < float(best[law + "_fixed_shape"]) <= p <= float(best[law + "_ten"]) <= 1,
                "Eccentric correction",
            )
            if sid not in SUPPLEMENT:
                require(
                    p <= float(best[law + "_bench"]) <= float(best[law + "_ten"])
                    and p <= float(best[law + "_rank_bench"]) <= 1,
                    "Benchmark correction",
                )
    return dict(
        hosts=len(targets),
        templates=len(SHAPES),
        benchmark_both=sum(
            max(float(r["wild_bench"]), float(r["gaussian_bench"])) < 0.01
            for r in targets.values()
            if r["wild_bench"]
        ),
    )


def check_eccentric_diagnostics(out):
    from collections import defaultdict

    from catalog import table
    from eccentric import SHAPES
    from physical import wilson
    from shared_noise import N_POST, SPECS
    from velocities import EXPERIMENTS, obs

    peaks = keyed(out, "eccentric")
    grid = read(out, "eccentric_grid")
    post = keyed(out, "eccentric_predictive")
    models = read(out, "eccentric_covariance")
    require(set(peaks) == set(post) == {r["source_id"] for r in models}, "Predictive coverage")
    for sid, r in post.items():
        original = peaks[sid]
        require(
            all(r[k] == original[k] for k in ("grid_day", "ecc", "phase", "score")),
            "Predictive statistic",
        )
        spec = [a for a in models if a["source_id"] == sid]
        require(
            [(float(a["gap_days"]), float(a["rho"])) for a in spec] == SPECS, "Missing noise law"
        )
        require(
            sum(int(a["draws"]) for a in spec) == N_POST == int(r["n_null"]),
            "Predictive draw count",
        )
        np.testing.assert_allclose(sum(float(a["post_weight"]) for a in spec), 1, atol=1.0e-8)
        require(
            0
            < float(r["chosen_shape_tail"])
            <= float(r["single_tail"])
            <= float(r["ten_tail"])
            <= 1,
            "Predictive correction",
        )
        require(0 < float(r["circular_tail"]) <= 1, "Circular tail")
        for tag in ["ten", "bench"]:
            if tag == "bench" and r["tier"] != "benchmark":
                require(r[tag + "_tail"] == "", "Incorrect benchmark")
                continue
            n = int(float(r[tag + "_exceed"]))
            p = float(r[tag + "_tail"])
            require(
                0 <= n <= N_POST and abs(p - (n + 1) / (N_POST + 1)) < 1.0e-8, "Predictive tail"
            )
            require(
                float(r["single_tail"]) <= p <= float(r["ten_tail"])
                and float(r["single_tail"]) <= float(r[tag + "_rank"]) <= 1,
                "Predictive family",
            )
            np.testing.assert_allclose(
                [float(r[tag + "_lo95"]), float(r[tag + "_hi95"])], wilson(n, N_POST), atol=1.0e-8
            )

    rv = table(ROOT, "nirspec")
    velocities = read(out, "eccentric_velocities")
    expected = {(e, ph, j, t, sign) for e, ph in SHAPES for j, t in EXPERIMENTS for sign in [-1, 1]}
    selected = [r for r in grid if r["source_id"] == WIDE]
    spectral = {}
    for r in velocities:
        e, ph, j, t, sign = [float(r[k]) for k in ("ecc", "phase", "jitter", "time_shift", "sign")]
        expected.remove((e, ph, j, t, sign))
        f = selected[SHAPES.index((e, ph))]
        require(
            r["source_id"] == WIDE
            and r["grid_day"] == f["grid_day"]
            and r["axis_mas"] == f["axis_mas"],
            "RV template",
        )
        dt, y, sigma = obs(rv, j, t)
        v = np.array([float(r["predicted_" + k]) for k in ("first", "second", "third")])
        flat = np.average(y, weights=sigma ** -2)
        chi = np.sum(((y - v) / sigma) ** 2)
        np.testing.assert_allclose(
            [
                np.average(v, weights=sigma ** -2),
                chi,
                np.ptp(v),
                np.sum(((y - flat) / sigma) ** 2),
                np.exp(-chi / 2.0),
            ],
            [flat] + [float(r[k]) for k in ("chi2", "rv_span", "flat_chi2", "tail_two_dof")],
            rtol=5.0e-7,
            atol=1.0e-7,
        )
        spectral[e, ph, j, t, sign] = v - float(r["gamma"])
        if sign == 1:
            np.testing.assert_allclose(
                spectral[e, ph, j, t, sign], -spectral[e, ph, j, t, -1], atol=1.0e-7
            )
    require(not expected, "Missing RV tests")

    keys = ("variant", "noise_scale", "mass_prior", "shape")
    reference = {tuple(r[k] for k in keys): r for r in read(out, "integrated_eccentric")}
    data = read(out, "eccentric_joint")
    rows = defaultdict(dict)
    for r in data:
        g = tuple(r[k] for k in keys)
        require(
            r["source_id"] == WIDE and int(r["n_rep"]) == 8 and int(r["n_per_rep"]) == 262144,
            "Integration dimensions",
        )
        require(
            0 < float(r["mean_e"]) < 0.9
            and 0 < float(r["mean_mj"]) < 12.538
            and float(r["min_effective_weight"]) > 1,
            "Orbit average",
        )
        require(
            0 <= float(r["local_fraction"]) + float(r["twice_fraction"]) <= 1, "Band probabilities"
        )
        require(r["covariance"] not in rows[g], "Duplicate integration")
        rows[g][r["covariance"]] = r
    require(
        set(rows) == set(reference) and len(data) == 3 * len(reference) == 96,
        "Joint integration coverage",
    )
    for g, d in rows.items():
        white, mixed, shared = [d[k] for k in ("independent", "mixture", "shared only")]
        fields = [
            "min_effective_weight",
            "astrometry_ratio",
            "joint_ratio",
            "relative_rv",
            "local_fraction",
            "mean_mj",
        ]
        np.testing.assert_allclose(
            [float(white[k]) for k in fields], [float(reference[g][k]) for k in fields], rtol=2.0e-7
        )
        q = float(white["null_white_weight"])
        require(
            0 <= q <= 1 and len({r["null_white_weight"] for r in d.values()}) == 1, "Noise weights"
        )
        for k in ["astrometry_ratio", "joint_ratio"]:
            np.testing.assert_allclose(
                q * float(white[k]) + (1 - q) * float(shared[k]), float(mixed[k]), rtol=2.0e-7
            )
    return dict(
        hosts=len(post),
        predictive_draws=N_POST,
        velocity_tests=len(velocities),
        joint_models=len(data),
        mixture_max_ratio=max(
            float(r["joint_ratio"]) for r in data if r["covariance"] == "mixture"
        ),
    )


def check_eccentric_splits(out):
    from eccentric import SHAPES
    from family import MODELS
    from followup import B16
    from search import score

    cv = read(out, "eccentric_cv")
    fixed = read(out, "eccentric_checks")
    winner = keyed(out, "eccentric")
    require(len(cv) == 48 and len(fixed) == 18, "Selected-source validation")
    totals = {}
    for sid in (WIDE, B16):
        target = winner[sid]
        tests = [r for r in fixed if r["source_id"] == sid]
        require(
            set(r["variant"] for r in tests)
            == set(MODELS) | {"AF1-4", "AF6-9", "reference", "difference", "joint"},
            "Fixed template variants",
        )
        for r in tests:
            f = float(r["free_gain"])
            response = float(r["response"])
            norm = (float(r["scale"]) / float(r["response_sigma"])) ** 2
            chi = float(r["chi2"])
            dof = int(r["dof"])
            np.testing.assert_allclose(
                [score(f / chi, dof), float(r["same_gain"])],
                [float(r["free_score"]), (2 * response - 1) * norm],
                rtol=1.0e-6,
                atol=1.0e-7,
            )
            require(f + 1.0e-6 >= response ** 2 * norm, "Free versus fixed waveform")
            if r["variant"] == "nominal":
                np.testing.assert_allclose(
                    [float(r["same_gain"]), response], [float(target["gain"]), 1], rtol=1.0e-7
                )
        for name in MODELS:
            selected = [r for r in cv if r["source_id"] == sid and r["variant"] == name]
            require([int(r["fold"]) for r in selected] == list(range(6)), "Coverage of time folds")
            ref = selected[0]
            n = int(ref["n_train"])
            require(sum(int(r["n_test"]) for r in selected) == n, "Coverage of test points")
            require(
                all(
                    float(a["test_end"]) < float(b["test_start"])
                    for a, b in zip(selected[1:], selected[2:])
                ),
                "Overlap of folds",
            )
            if name == "nominal":
                require(
                    ref["day"] == target["grid_day"] and ref["train_score"] == target["score"],
                    "Full-data eccentric control",
                )
                totals[sid] = dict(
                    n_near=sum(r["same_band"] == "True" for r in selected[1:]),
                    n_positive=sum(float(r["gain"]) > 0 for r in selected[1:]),
                )
            for r in selected:
                require(
                    int(r["n_test"]) + int(r["n_train"]) == n
                    and (float(r["ecc"]), float(r["phase"])) in SHAPES,
                    "Time split",
                )
                p = float(r["day"])
                a = float(r["axis_mas"])
                cond = abs(1.0 / p - 1.0 / float(target["grid_day"])) < 0.5 / float(r["train_span"])
                require(cond == (r["same_band"] == "True"), "Frequency test")
                coeff = np.array([float(r[k]) for k in "AFBG"]).reshape(2, 2)
                mass_angle = reflex(
                    p, float(r["dark_mj"]), float(target["host_mj"]), float(target["parallax_mas"])
                )
                np.testing.assert_allclose(
                    [a, a], [mass_angle, np.linalg.norm(coeff, 2)], rtol=1.0e-7
                )
                if int(r["fold"]):
                    np.testing.assert_allclose(
                        float(r["gain"]),
                        float(r["null_error"]) - float(r["wave_error"]),
                        rtol=1.0e-6,
                        atol=1.0e-6,
                    )
                if sid == WIDE:
                    best = min(float(r["chi_minus"]), float(r["chi_plus"]))
                    np.testing.assert_allclose(
                        best - float(r["chi_constant"]),
                        float(r["best_rv_delta"]),
                        rtol=1.0e-7,
                        atol=1.0e-8,
                    )
                else:
                    require(not r["chi_plus"], "Keck velocities apply to one target only")
    return totals


def check_unified(out):
    """Reconcile all trial pools against the core, extra and formal-only tables."""
    from collections import defaultdict

    from eccentric import SHAPES

    info = json.loads((out / "expanded_trials.json").read_text())
    main = keyed(out, "optimal_residuals")
    members = keyed(out, "companions")
    formal = {sid for sid in main if members[sid]["formal_pair"] == "True"}
    extra = {r["source_id"] for r in read(out, "additional")}
    all_sources = set(main) | extra
    formal |= extra
    joint = keyed(out, "expanded_joint_inputs")
    ref = {sid for sid, r in joint.items() if r["status"] == "test"}
    require(
        set(joint) == all_sources
        and len(all_sources) == 126
        and len(formal) == 57
        and len(ref) == 124
        and formal <= ref,
        "Combined joint coverage",
    )
    require({k for k, r in joint.items() if r["cohort"] == "supplement"} == extra, "Joint cohort")
    sets = {
        "expanded_formal": formal,
        "expanded_shapes": all_sources,
        "expanded_shapes_formal": formal,
        "expanded_joint": ref,
        "expanded_joint_formal": formal,
    }
    tables = {"expanded": read(out, "expanded")}
    result = {}
    for tag, ids in sets.items():
        rows = read(out, tag)
        tables[tag] = rows
        n = validate_pool(rows, info[tag], ids)
        require(
            all((r["formal_pair"] == "True") == (r["source_id"] in formal) for r in rows),
            "Formal subset " + tag,
        )
        if tag.startswith("expanded_joint"):
            pairs = set()
            for r in rows:
                j = joint[r["source_id"]]
                require(
                    r["companion_id"] == j["companion_id"]
                    and r["visits"] == j["target_visits"]
                    and r["reference_visits"] == j["ref_visits"]
                    and int(r["matched"]) <= min(int(r["visits"]), int(r["reference_visits"])),
                    "Joint comparison identity",
                )
                pairs.add(tuple(sorted((r["source_id"], r["companion_id"]))))
            require(len(pairs) == info[tag]["pairs"], "Pair count")
        result[tag] = dict(hosts=len(ids), both_below_1pct=n)
    # Increasing the set of targets cannot change an individual fit or
    # decrease the maximum-statistic probability at the same score.
    for a, b in [
        ("expanded_formal", "expanded"),
        ("expanded_shapes_formal", "expanded_shapes"),
        ("expanded_joint_formal", "expanded_joint"),
        ("resolved", "expanded_joint"),
        ("resolved_formal", "expanded_joint_formal"),
        ("shapes", "expanded_shapes"),
        ("shapes_formal", "expanded_shapes_formal"),
    ]:
        comparison = {(r["source_id"], r["window"]): r for r in tables[b]}
        small = tables[a] if a in tables else read(out, a)
        for r in small:
            v = comparison[r["source_id"], r["window"]]
            require(
                all(r[k] == v[k] for k in ["axis_mas", "score", "grid_day", "winner"]),
                "Reproduced winners " + a,
            )
            for law in ("wild", "gaussian"):
                require(
                    r[law + "_source"] == v[law + "_source"]
                    and r[law + "_source_union"] == v[law + "_source_union"]
                    and float(r[law + "_union"]) <= float(v[law + "_union"]),
                    "Reproduced tails " + a,
                )
    windows = {(r["source_id"], r["window"]): r for r in tables["expanded"]}
    ecc = {(r["source_id"], r["window"]): r for r in tables["expanded_shapes"]}
    extra_grid = defaultdict(list)
    for r in read(out, "additional_shape_grid"):
        extra_grid[r["source_id"], r["window"]].append(r)
    require(set(extra_grid) == {k for k in windows if k[0] in extra}, "Supplementary shapes")
    for key, items in extra_grid.items():
        require(
            [(float(r["ecc"]), float(r["phase"])) for r in items] == SHAPES,
            "Supplemental eccentric templates",
        )
        require(
            all(items[0][k] == windows[key][k] for k in ("axis_mas", "score", "grid_day")),
            "New circular comparison",
        )
        require(
            max(float(r["score"]) for r in items) == float(ecc[key]["score"])
            and any(all(r[k] == ecc[key][k] for k in r) for r in items),
            "New eccentric choice",
        )
        for r in items:
            np.testing.assert_allclose(
                np.linalg.norm(np.array([float(r[k]) for k in "AFBG"]).reshape(2, 2), 2),
                float(r["axis_mas"]),
                rtol=1.0e-7,
                atol=1.0e-7,
            )
            require(
                float(r["axis_mas"]) <= float(r["limit_mas"]) + 1.0e-7, "New orbit exceeds limit"
            )
    return result


def check_expanded_recovery(out):
    from collections import defaultdict

    from expanded_sensitivity import MASSES, PERIODS
    from physical import wilson

    reference = keyed(out, "expanded", winner="True")
    meta = keyed(out, "scales", period_d="100", moon_mj="1")
    formal = set(keyed(out, "expanded_formal", winner="True"))
    cuts = {
        "expanded": json.loads((out / "additional.json").read_text())["expanded"],
        "formal": json.loads((out / "expanded_trials.json").read_text())["expanded_formal"],
    }
    by_scope = {
        name: max(r[k + "_union_99"] for k in ("wild", "gaussian")) for name, r in cuts.items()
    }
    require(by_scope["expanded"] >= by_scope["formal"], "Survey thresholds")
    expected = set()
    for sid, source in reference.items():
        for p in PERIODS:
            for m in MASSES:
                if m > float(source["cap_mj"]) or 2 * p > float(meta[sid]["span_days"]):
                    continue
                expected.add(("expanded", sid, p, m))
                if sid in formal:
                    expected.add(("formal", sid, p, m))
    groups = defaultdict(list)
    rows = {}
    empty = {}
    for r in read(out, "expanded_recovery"):
        where, sid = r["scope"], r["source_id"]
        p, m = float(r["period_d"]), float(r["moon_mj"])
        key = (where, sid, p, m)
        require(key in expected and int(r["n"]) == 256, "Injection eligibility")
        expected.remove(key)
        rows[key] = r
        h, a = float(reference[sid]["host_mj"]), float(reference[sid]["parallax_mas"])
        k, j, n, old, plus, minus = map(
            int,
            [
                r[v]
                for v in ("correct", "within_ten_pct", "above", "reference_hits", "added", "lost")
            ],
        )
        require(
            0 <= k <= n <= 256
            and 0 <= j <= n
            and old + plus - minus == k
            and 0 <= plus <= k
            and 0 <= minus <= old <= 256,
            "Paired signal trials",
        )
        require(empty.setdefault(key[:3], old) == old, "Shared reference noise")
        groups[where, p, m].append(r)
        np.testing.assert_allclose(
            [float(r[v]) for v in ("axis_mas", "threshold", "fraction", "lo95", "hi95")],
            [reflex(p, m, h, a), by_scope[where], k / 256.0, *wilson(k, 256)],
            rtol=1.0e-7,
            atol=1.0e-9,
        )
    require(not expected, "Missing injection tests")
    for (scope, sid, p, m), r in rows.items():
        if scope == "formal":
            for k in ("above", "correct", "within_ten_pct", "reference_hits"):
                require(int(rows["expanded", sid, p, m][k]) <= int(r[k]), "Nested sensitivity")
    report = {}
    for r in read(out, "expanded_sensitivity"):
        scope, p, m = r["scope"], float(r["period_d"]), float(r["moon_mj"])
        cell = groups.pop((scope, p, m))
        fractions = np.array([float(a["fraction"]) for a in cell])
        require(
            int(r["sources"]) == len(cell) and int(r["trials"]) == 256 * len(cell),
            "Recovery denominator",
        )
        for field in ("correct", "added", "lost", "reference_hits", "within_ten_pct"):
            require(int(r[field]) == sum(int(a[field]) for a in cell), "Recovery totals")
        np.testing.assert_allclose(
            [
                float(r[k])
                for k in ("fraction", "median_fraction", "best_fraction", "above_half", "above_90")
            ],
            [
                fractions.mean(),
                np.median(fractions),
                fractions.max(),
                sum(fractions >= 0.5),
                sum(fractions >= 0.9),
            ],
            rtol=1.0e-7,
            atol=1.0e-9,
        )
        if m == 1.0 and scope == "expanded":
            report[str(p)] = dict(
                recovered=int(r["correct"]),
                trials=int(r["trials"]),
                reference=int(r["reference_hits"]),
            )
    require(not groups, "Unreported injection groups")
    return dict(cells=len(rows), orbits=sum(k[0] == "expanded" for k in rows) * 256, one_mj=report)


def check_scales(out):
    from collections import defaultdict

    from scipy.stats import norm

    from scales import MASSES, NEPTUNE, PERIODS, TAIL

    cases = defaultdict(list)
    hosts = keyed(out, "expanded", winner="True")
    for r in read(out, "scales"):
        cases[r["source_id"]].append(r)
    require(set(hosts) == set(cases), "Scale host list")
    z = norm.isf(TAIL)
    report = {"hosts": len(cases), "periods": len(PERIODS), "masses": len(MASSES)}
    for sid, items in cases.items():
        require(
            [(float(r["period_d"]), float(r["moon_mj"])) for r in items]
            == [(p, m) for p in PERIODS for m in MASSES],
            "Scale examples",
        )
        for r in items:
            h, m, p, d, a, rms, best, factor, scaled = map(
                float,
                [
                    r[x]
                    for x in (
                        "host_mj",
                        "moon_mj",
                        "period_d",
                        "parallax_mas",
                        "axis_uas",
                        "rms_snr",
                        "max_snr",
                        "null_scale",
                        "scaled_max_snr",
                    )
                ],
            )
            require(
                r["cohort"] == {"main": "core", "supplement": "supplement"}[hosts[sid]["sample"]]
                and int(r["n"]) >= 20
                and float(r["span_days"]) >= 900,
                "Scale inputs",
            )
            require(
                (r["within_cap"] == "True") == (m <= min(0.3 * h, 13.0))
                and (r["two_cycles"] == "True") == (2 * p <= float(r["span_days"])),
                "Scale flags",
            )
            require(
                0 < rms <= best and 0 < float(r["retained_power"]) <= 1.00000001,
                "Projected signal size",
            )
            np.testing.assert_allclose(
                [reflex(p, m, h, d) * 1.0e3, best / factor, h, d],
                [a, scaled, float(hosts[sid]["host_mj"]), float(hosts[sid]["parallax_mas"])],
                rtol=1.0e-7,
            )
        for col, val in [
            ("max_snr", "ideal_max_power"),
            ("scaled_max_snr", "scaled_ideal_max_power"),
        ]:
            np.testing.assert_allclose(
                [float(r[val]) for r in items],
                norm.sf(z - np.array([float(r[col]) for r in items])),
                rtol=1.0e-7,
            )
    for p in [7.0, 100.0, 300.0, 800.0]:
        rows = [
            r
            for seq in cases.values()
            for r in seq
            if float(r["period_d"]) == p and float(r["moon_mj"]) == NEPTUNE
        ]
        report["best_neptune_power_" + str(int(p))] = max(float(r["ideal_max_power"]) for r in rows)
    return report


def check_forecast(out):
    from eccentric import SHAPES
    from followup import B16
    from forecast import LAWS

    trials = read(out, "forecast")
    folds = read(out, "forecast_folds")
    cross = {
        (r["source_id"], r["fold"]): r
        for r in read(out, "eccentric_cv")
        if r["variant"] == "nominal" and r["fold"] != "0"
    }
    peaks = keyed(out, "eccentric")
    group = {sid for sid, r in peaks.items() if r["tier"] == "benchmark"}
    expected = group | {B16}
    require(len(expected) == 8 and len(trials) == 24 and len(folds) == 40, "Forecast counts")
    require(
        set(r["source_id"] for r in folds) == set(r["source_id"] for r in trials) == expected,
        "Forecast sample",
    )
    counts = {}
    for sid in expected:
        parts = [r for r in folds if r["source_id"] == sid]
        rows = [r for r in trials if r["source_id"] == sid]
        require(
            [int(r["fold"]) for r in parts] == list(range(1, 6))
            and [r["noise"] for r in rows] == list(LAWS),
            "Forecast sets",
        )
        visits = int(peaks[sid]["n_visits"])
        require(sum(int(r["n_test"]) for r in parts) == visits, "Forecast visit coverage")
        for f in parts:
            require(
                int(f["n_train"]) + int(f["n_test"]) == visits
                and (float(f["ecc"]), float(f["phase"])) in SHAPES
                and 1 <= float(f["day"]) <= 300,
                "Forecast shape or split",
            )
            vals = np.array(
                [float(f[k]) for k in ("day", "ecc", "phase", "null_error", "wave_error", "gain")]
            )
            np.testing.assert_allclose(vals[3] - vals[4], vals[5], rtol=2.0e-6, atol=2.0e-7)
            if sid in (B16, WIDE):
                initial = cross[sid, f["fold"]]
                np.testing.assert_allclose(
                    vals,
                    [
                        float(initial[k])
                        for k in ("day", "ecc", "phase", "null_error", "wave_error", "gain")
                    ],
                    rtol=1.0e-6,
                    atol=3.0e-6,
                )
        a = sum(float(r["null_error"]) for r in parts)
        b = sum(float(r["wave_error"]) for r in parts)
        band = [
            (
                1 / float(r["day"]) - 0.5 / float(r["train_span"]),
                1 / float(r["day"]) + 0.5 / float(r["train_span"]),
            )
            for r in parts
        ]
        overlap = max(sum(l <= y <= u for l, u in band) for x, y in band)
        positive = sum(float(r["gain"]) > 0 for r in parts)
        counts[sid] = dict(improvement=round(1 - b / a, 6), positive=positive, overlap=overlap)
        for r in rows:
            n = int(r["n"])
            k = int(r["as_large"])
            p = float(r["individual_tail"])
            require(
                n == 9999 and 0 <= k <= n and abs((1 + k) / (1 + n) - p) < 1.0e-9, "Forecast tail"
            )
            np.testing.assert_allclose(
                [a, b, 1 - b / a],
                [float(r[k]) for k in ("null_error", "wave_error", "improvement")],
                rtol=1.0e-6,
                atol=1.0e-7,
            )
            require(
                positive == int(r["n_positive"]) and overlap == int(r["overlap"]), "Forecast counts"
            )
            require(
                0 <= int(r["both"]) <= min(int(r["positive_five"]), int(r["common_four"]))
                and max(int(r["positive_five"]), int(r["common_four"])) <= n,
                "Pattern frequencies",
            )
            if sid in group:
                require(
                    p <= float(r["benchmark_tail"]) <= 1 and p <= float(r["benchmark_rank"]) <= 1,
                    "Forecast trial correction",
                )
                for k in ["both", "positive_five", "common_four"]:
                    require(int(r[k]) <= int(r["any_" + k]) <= n, "Forecast union counts")
            else:
                require(
                    not r["benchmark_tail"] and not r["benchmark_rank"], "Post-selected comparison"
                )
    for law in LAWS:
        subset = [r for r in trials if r["source_id"] in group and r["noise"] == law]
        for key in ("any_positive_five", "any_common_four", "any_both"):
            require(len({r[key] for r in subset}) == 1, "Common benchmark simulations")
    return dict(
        components=len(expected),
        predictions=len(folds),
        simulations_per_model=9999,
        summaries=counts,
    )


def check_resolved(out):
    summary = json.loads((out / "resolved.json").read_text())
    ledger = keyed(out, "resolved_inputs")
    require(set(ledger) == set(keyed(out, "optimal_residuals")), "Comparison coverage")
    selected = {k for k, r in ledger.items() if r["status"] == "test"}
    strict = {k for k in selected if ledger[k]["formal_pair"] == "True"}
    rows = read(out, "resolved")
    formal = read(out, "resolved_formal")
    both = validate_pool(rows, summary, selected)
    joint = validate_pool(formal, summary["formal"], strict)
    grouped = set()
    keyed_rows = {(r["source_id"], r["window"]): r for r in rows}
    for r in rows:
        sid = r["source_id"]
        ref = r["companion_id"]
        old = ledger[sid]
        require(
            ref == old["companion_id"]
            and r["visits"] == old["target_visits"]
            and r["reference_visits"] == old["ref_visits"],
            "Joint identity",
        )
        require(
            r["matched"] == old["matched"]
            and int(r["matched"]) <= min(int(r["visits"]), int(r["reference_visits"])),
            "Differential visits",
        )
        require(
            float(r["score"]) <= float(r["free_score"]) + 1.0e-7
            and min(float(r["scale"]), float(r["ref_scale"])) > 0.0,
            "Joint score",
        )
        if ref in selected:
            swapped = keyed_rows[ref, r["window"]]
            require(
                r["chi2"] == swapped["chi2"]
                and r["plx0"] == swapped["plx0"]
                and swapped["companion_id"] == sid,
                "Reciprocal fit mismatch",
            )
        grouped.add(tuple(sorted([sid, ref])))
    require(summary["pairs"] == len(grouped), "Joint sample size")
    for r in formal:
        original = keyed_rows[r["source_id"], r["window"]]
        require(
            r["score"] == original["score"]
            and all(
                float(r[law + "_union"]) <= float(original[law + "_union"])
                for law in ("wild", "gaussian")
            ),
            "Resolved-pair subset",
        )
    return dict(
        hosts=len(selected),
        systems=len(grouped),
        formal_hosts=len(strict),
        both=both,
        formal_both=joint,
        differential=sum(r.get("diff_status") == "test" for r in ledger.values()),
    )


def check_evidence(out):
    from evidence import CEILINGS, EARTH, NEPTUNE
    from search import score

    base = keyed(out, "optimal_residuals")
    cut = json.loads((out / "optimal.json").read_text())["optimal_residuals"]
    threshold = max(cut[k + "_all_99"] for k in ("wild", "gaussian"))
    window = json.loads((out / "windows.json").read_text())
    require(
        threshold <= max(window[k + "_union_99"] for k in ("wild", "gaussian")) + 1.0e-8,
        "Bounds require the same or higher critical score",
    )
    more = keyed(out, "additional", window="short")
    base.update(more)
    data = read(out, "evidence_bounds") + read(out, "additional_bounds")
    expanded = json.loads((out / "additional.json").read_text())["expanded"]
    require(
        threshold <= max(expanded[k + "_union_99"] for k in ("wild", "gaussian")),
        "Additional bounds require the same or higher critical score",
    )
    ids = Counter(r["source_id"] for r in data)
    require(set(ids) == set(base) and set(ids.values()) == {len(CEILINGS) + 1}, "Bound coverage")
    for sid, original in base.items():
        selected = [r for r in data if r["source_id"] == sid]
        require(
            [float(r["max_period_d"]) for r in selected[:-1]] == list(CEILINGS), "Period ranges"
        )
        require(
            selected[-1]["full_baseline"] == "True"
            and float(selected[-1]["max_period_d"]) >= 900.0,
            "Full period",
        )
        require(len({r["axis_floor_mas"] for r in selected}) == 1, "Common box floor")
        for r in selected:
            h = float(r["host_mj"])
            par = float(r["parallax_mas"])
            p = float(r["max_period_d"])
            gain, chi = float(r["gain_required"]), float(r["chi2"])
            dof = int(r["dof"])
            require(
                0 < gain < chi and int(r["cells"]) > 0 and float(r["tail_from_per_day"]) > 1.0 / p,
                "Check continuum",
            )
            if sid in more:
                degrees = (
                    int(original["n"])
                    - 4
                    - 2 * int(original["order"])
                    - (4 if original["nuisance_d"] else 0)
                )
                np.testing.assert_allclose(
                    [
                        score(gain / chi, dof),
                        score(float(original["gain"]) / chi, dof),
                        dof,
                        float(r["threshold"]),
                    ],
                    [threshold, float(original["score"]), degrees, threshold],
                    rtol=1.0e-7,
                )
            else:
                np.testing.assert_allclose(
                    [score(gain / chi, dof), chi, dof, float(r["threshold"])],
                    [threshold, float(original["null_chi2"]), int(original["dof"]), threshold],
                    rtol=1.0e-7,
                )
            floor = float(r["axis_floor_mas"])
            corr = chi * (1.0 - np.sqrt(1.0 - gain / chi))
            tighter = max(floor * p ** (-2.0 / 3.0), corr / float(r["support_upper"]))
            for host, anykey, circkey in [
                (h, "any_e_floor_mj", "circular_floor_mj"),
                (13.0, "any_e_at_13_mj", "circular_at_13_mj"),
            ]:
                m1, m2 = float(r[anykey]), float(r[circkey])
                require(0 < m1 <= m2 + 1.0e-7, "Bound hierarchy")
                np.testing.assert_allclose(
                    [reflex(p, m1, host, par), reflex(1.0, m2, host, par)],
                    [floor, tighter],
                    rtol=1.0e-7,
                )
            if r["full_baseline"] == "True":
                upper = float(r["folded_support"])
                require(int(r["folded_intervals"]) > 0 and upper > 0, "Folded phase intervals")
                expected = min(
                    floor * (0.5 * p) ** (-2.0 / 3.0), max(floor * p ** (-2.0 / 3.0), corr / upper)
                )
                for host, mkey, akey in [
                    (h, "folded_floor_mj", "any_e_floor_mj"),
                    (13.0, "folded_at_13_mj", "any_e_at_13_mj"),
                ]:
                    m = float(r[mkey])
                    require(m >= float(r[akey]) - 1.0e-8, "Folded certificate no weaker than box")
                    np.testing.assert_allclose(reflex(1.0, m, host, par), expected, rtol=1.0e-7)
                for k, mass in [("earth", EARTH), ("neptune", NEPTUNE)]:
                    value = float(r[k + "_folded_score_upper"])
                    require(
                        0 <= value <= float(r[k + "_any_e_score_upper"]) + 1.0e-8, "Folded score"
                    )
                    if mass < float(r["folded_floor_mj"]):
                        require(value < threshold + 1.0e-7, "Folded score certificate")
            else:
                require(not r["folded_support"], "Unexpected phase certificate")
            for k, mass in [("earth", EARTH), ("neptune", NEPTUNE), ("tenth", 0.1), ("one", 1.0)]:
                any_score = float(r[k + "_any_e_score_upper"])
                circ_score = float(r[k + "_circular_score_upper"])
                require(0 <= circ_score <= any_score + 1.0e-8, "Signal upper bounds")
                if mass < float(r["circular_floor_mj"]):
                    require(circ_score < threshold + 1.0e-7, "Circular certificate")
                if mass < float(r["any_e_floor_mj"]):
                    require(any_score < threshold + 1.0e-7, "Arbitrary waveform certificate")
    return dict(
        cells=len(data),
        hosts=len(ids),
        min_circular_mj=min(float(r["circular_floor_mj"]) for r in data),
        min_box_mj=min(float(r["any_e_floor_mj"]) for r in data),
        min_arbitrary_mj=min(float(r["folded_floor_mj"]) for r in data if r["folded_floor_mj"]),
        max_neptune_score=max(
            float(r["neptune_folded_score_upper"]) for r in data if r["folded_floor_mj"]
        ),
    )


def check_sips(out):
    from sips import AGES, IDS, JUP, MASSES, PERIODS

    data = read(out, "sips")
    require(
        len(data) == 6
        and {(r["source_id"], r["scenario"]) for r in data}
        == {(sid, age) for age in AGES for sid in IDS},
        "SIPS mass cases",
    )
    cutoff = json.loads((out / "sips.json").read_text())
    expected = {}
    for r in data:
        sid = r["source_id"]
        masses = AGES[r["scenario"]]
        h = masses[IDS.index(sid)] * JUP
        cap = min(0.3 * h, 13.0)
        proj = 1000 * float(r["sep_arcsec"]) / float(r["parallax_mas"])
        expected_acc = 4 * np.pi ** 2 * sum(masses) * float(r["parallax_mas"]) / proj ** 2
        np.testing.assert_allclose(
            [proj, h, cap, expected_acc],
            [float(r[k]) for k in ("projected_au", "host_mj", "cap_mj", "max_accel")],
            rtol=1.0e-7,
        )
        require(float(r["dark_mj"]) <= cap + 1.0e-7 and float(r["accel_se"]) > 0, "SIPS fit")
        require(
            int(r["n_null"]) == 9999 and int(r["matches"]) == 76 and int(r["n"]) in (76, 87),
            "SIPS sample",
        )
        for law in ("wild", "gaussian"):
            p = float(r[law + "_source"])
            require(
                0 < p <= float(r[law + "_six"]) <= 1
                and p <= float(r[law + "_rank_six"]) <= 1
                and cutoff[law] > 0,
                "SIPS trials",
            )
            for period in PERIODS:
                for mass in MASSES:
                    if mass <= cap and period <= float(r["upper_d"]):
                        expected[(sid, r["scenario"], law, period, mass)] = reflex(
                            period, mass, h, float(r["parallax_mas"])
                        )
    trials = read(out, "sips_recovery")
    for r in trials:
        key = (r["source_id"], r["scenario"], r["noise"], float(r["period_d"]), float(r["moon_mj"]))
        np.testing.assert_allclose(expected.pop(key), float(r["axis_mas"]), rtol=1.0e-7)
        n, k = int(r["n"]), int(r["correct"])
        require(
            n == 256
            and 0 <= k <= int(r["above"]) <= n
            and abs(k / n - float(r["fraction"])) < 1.0e-8,
            "SIPS counts",
        )
        require(
            float(r["lo95"]) <= k / n + 1.0e-8 and k / n <= float(r["hi95"]) + 1.0e-8,
            "SIPS interval",
        )
    require(not expected, "SIPS injection coverage")
    return dict(variants=len(data), injections=len(trials) * 256)


def check_optimal(out):
    from search import score

    summary = json.loads((out / "optimal.json").read_text())
    expected = {sid: r for sid, r in keyed(out, "combined").items() if r["limited_score"]}
    first = keyed(out, "optimal")
    res = keyed(out, "optimal_residuals")
    for name, rows in [("optimal", first), ("optimal_residuals", res)]:
        require(
            set(rows) == set(expected) and len(rows) == len(read(out, name)) == 93,
            "Optimal coverage",
        )
        stats = summary[name]
        require(stats["sources"] == 93 and stats["benchmarks"] == 7, "Optimised sample")
        for sid, r in rows.items():
            old = expected[sid]
            require(r["name"] == old["name"] and int(r["n_null"]) == 9999, "Optimised identity")
            if name == "optimal":
                require(
                    r["radial_day"] == old["limited_day"]
                    and r["radial_score"] == old["limited_score"],
                    "Changed radial search",
                )
                require(
                    float(r["score"]) <= float(old["open_score"]) + 1.0e-7,
                    "Limited orbit larger than unrestricted",
                )
            require(float(r["score"]) + 1.0e-7 >= float(r["radial_score"]), "Optimisation loss")
            fit = score(float(r["gain"]) / float(r["null_chi2"]), int(r["dof"]))
            np.testing.assert_allclose(fit, float(r["score"]), rtol=1.0e-7)
            lim = reflex(
                float(r["grid_day"]),
                float(r["cap_mj"]),
                float(r["host_mj"]),
                float(r["parallax_mas"]),
            )
            np.testing.assert_allclose(lim, float(r["limit_mas"]), rtol=1.0e-7)
            require(
                float(r["axis_mas"]) <= lim + 1.0e-7
                and float(r["dark_mj"]) <= float(r["cap_mj"]) + 1.0e-6,
                "Optimised orbit too large",
            )
            matrix = np.array([float(r[k]) for k in ("cos_E", "sin_E", "cos_N", "sin_N")]).reshape(
                2, 2
            )
            np.testing.assert_allclose(
                np.linalg.svd(matrix, compute_uv=False),
                [float(r["axis_mas"]), float(r["minor_mas"])],
                rtol=1.0e-8,
                atol=1.0e-8,
            )
            require(
                0 <= float(r["subday_score_upper"]) <= float(r["subday_box_score"]) + 1.0e-8,
                "Sub-day bounds",
            )
            for law in ("wild", "gaussian"):
                p = float(r[law + "_source"])
                global_p = float(r[law + "_all"])
                floor = float(r[law + "_subday_floor"])
                require(
                    0.0001 <= p <= global_p <= 1 and p <= float(r[law + "_rank_all"]) <= 1,
                    "Optimised simulation hierarchy",
                )
                require(0.0001 <= floor <= 1, "Bad sub-day probability bound")
                if float(r["subday_score_upper"]) <= float(r["score"]):
                    require(floor >= global_p, "Inconsistent sub-day probabilities")
                if r["tier"] == "benchmark":
                    require(p <= float(r[law + "_bench"]) <= global_p, "Optimised benchmark tails")
        for kind, stat in [("both_below_1pct", "all"), ("subday_unresolved", "subday_floor")]:
            hits = sum(
                max(float(r[law + "_" + stat]) for law in ("wild", "gaussian")) < 0.01
                for r in rows.values()
            )
            require(stats[kind] == hits, "Optimised results summary")
    short = {
        sid: r
        for sid, r in keyed(out, "catalog_orbits").items()
        if sid in expected and float(r["period"]) <= 300
    }
    changed = {sid for sid in first if first[sid]["nuisance_period"] != res[sid]["nuisance_period"]}
    require(changed == set(short) and len(changed) == 3, "Short catalogue controls")
    for sid in changed:
        np.testing.assert_allclose(
            float(res[sid]["nuisance_period"]), float(short[sid]["period"]), rtol=1.0e-7
        )
    for sid in set(first) - changed:
        for k in [
            "grid_day",
            "axis_mas",
            "wild_source",
            "gaussian_source",
            "score",
            "subday_score_upper",
        ]:
            require(first[sid][k] == res[sid][k], "Unchanged baseline disagrees")
    return summary


def physical_checks(out):
    j17 = "4111704752338441856"
    grid = read(out, "long_physics")
    index = {(r["source_id"], r["variant"], r["bound"], r["kepler"]): r for r in grid}
    require(len(index) == 72, "Physical long orbit variants")
    for (sid, key, bound, kepler), r in index.items():
        chi = float(r["chi2"])
        np.testing.assert_allclose(float(r["chi2_null"]) - chi, float(r["gain"]), rtol=1.0e-7)
        np.testing.assert_allclose(
            float(r["axis_mas"]),
            float(r["axis_ratio"])
            * reflex(float(r["day"]), 13.0, 13.0 / 0.30, float(r["assumed_plx"])),
            rtol=1.0e-7,
        )
        if bound == "True":
            require(float(r["axis_ratio"]) <= 1 + 1.0e-7, "Physical ceiling violated")
        else:
            require(
                chi <= float(index[sid, key, "True", kepler]["chi2"]) + 1.0e-5,
                "Restricted fit improves over unrestricted",
            )
            if sid == j17:
                require(float(r["axis_ratio"]) > 1, "J1726 orbit fits the adopted mass scale")
        if kepler == "True":
            require(
                chi <= float(index[sid, key, bound, "False"]["chi2"]) + 1.0e-5,
                "Circular fit better than nested eccentric",
            )
    baseline = read(out, "j1726_residual")[0]
    d = read(out, "j1726_visits")
    require(
        sum(int(r["n"]) for r in d) == 403 and len({r["transit_id"] for r in d}) == len(d),
        "J1726 visit coverage",
    )
    np.testing.assert_allclose(
        sum(float(r["gain"]) for r in d), float(baseline["gain"]), rtol=1.0e-7
    )
    for r in d:
        require(
            abs(float(r["null_mas"]) - float(r["orbit_mas"]) - float(r["residual_mas"])) < 1e-7,
            "J1726 displacement",
        )
    diagnostic = json.loads((out / "imaging.json").read_text())
    band = read(out, "j1726_imaging")
    require(len(band) == diagnostic["n_detections"] == 5, "Missing PS1 measurement")
    require(
        sum((int(r["infoFlag"]) & 16384) > 0 for r in band) == diagnostic["n_ext_limit"],
        "PS1 flags",
    )
    require(
        sum((int(r["infoFlag2"]) & 32) > 0 for r in band) == diagnostic["n_on_burntool"],
        "PS1 burntool flags",
    )
    relative = read(out, "j1726_chromatic")
    require(len(relative) == diagnostic["n_comparisons"] + 1 == 3, "Imaging comparisons")
    observed = next(r for r in relative if r["is_target"] == "True")
    z, y = [
        next(r for r in band if r["detect_id"] == observed[k + "_detection"]) for k in ("z", "y")
    ]
    require(
        z["band"] == "z"
        and y["band"] == "y"
        and z["ps1_id"] == y["ps1_id"] == diagnostic["ps1_id"],
        "Band match",
    )
    np.testing.assert_allclose(
        (float(z["mjd"]) - float(y["mjd"])) * 1440, diagnostic["ps1_z_y_minutes"]
    )
    for r in relative:
        np.testing.assert_allclose(
            np.hypot(float(r["y_minus_z_east"]), float(r["y_minus_z_north"])),
            float(r["shift_arcsec"]),
        )
    for r in read(out, "j1726_vhs"):
        require(float(r["sep_arcsec"]) < 0.6 < float(r["alternative_arcsec"]), "VHS position")
        np.testing.assert_allclose(float(r["j"]) - float(r["ks"]), float(r["j_minus_ks"]))
    axes = read(out, "j1726_alignment")
    require(len(axes) == 15, "Directional tests")
    for a in axes:
        require(
            -1.0e-5 <= float(a["chi_cost"]) and 0 <= float(a["delta_deg"]) <= 90, "Axis restriction"
        )
        require(
            float(a["aligned_gain"]) + 1.0e-5 >= float(a["gain_at_free_day"]),
            "Aligned optimisation",
        )
        if a["variant"] == "quadratic":
            np.testing.assert_allclose(float(a["free_day"]), float(baseline["day"]))
            np.testing.assert_allclose(float(a["major_mas"]), float(baseline["alpha_mas"]))
    sky = read(out, "j1726_field_visits")
    assert_ids = {r["reference_id"] for r in axes if r["reference_id"]}
    require(len(assert_ids) == 3 and len(sky) == 3 * len(d), "Nearest three stars")
    for star in assert_ids:
        sample = [r for r in sky if r["reference_id"] == star]
        require(
            [r["transit_id"] for r in sample] == [r["transit_id"] for r in d], "Neighbour cadence"
        )
        for band in ("g", "rp"):
            summary = next(
                r
                for r in read(out, "j1726_field_flux")
                if r["reference_id"] == star and r["band"] == band
            )
            times = [float(r[band + "_dt_s"]) for r in sample if r[band + "_dt_s"]]
            require(
                len(times) == int(summary["matched"]) and max(map(abs, times)) <= 90,
                "Cross-source times",
            )
            require(
                sum(v["reference_observed"] == "True" for v in sample)
                == int(summary["astrometric_matches"]),
                "Astrometric comparison",
            )
            if len(times) >= 20:
                require(
                    0 < float(summary["full_fap"]) <= 1 and 0 < float(summary["trim_fap"]) <= 1,
                    "Photometry trial",
                )
    for r in read(out, "j1726_field_checks"):
        require(
            float(r["gain_at_trial"]) <= float(r["gain"]) + 1.0e-5 and int(r["n"]) >= 20,
            "Field solution",
        )
        np.testing.assert_allclose(float(r["trial_d"]), float(baseline["day"]))
    weights = {}
    for r in read(out, "predictive_noise"):
        weights.setdefault((r["source_id"], r["variant"]), []).append(r)
    require(len(weights) == 28, "Missing posterior predictive nulls")
    for rows in weights.values():
        require(
            len(rows) == 9 and sum(int(r["draws"]) for r in rows) == 19999, "Posterior noise draws"
        )
        np.testing.assert_allclose(sum(float(r["post_weight"]) for r in rows), 1.0, rtol=1e-7)
    for r in read(out, "predictive_models"):
        require(
            float(r["individual_tail"]) <= float(r["benchmark_tail"]) <= float(r["adjusted_minp"]),
            "Predictive model trials",
        )
    for r in read(out, "pair_checks"):
        require(
            0 < int(r["matched"]) <= min(int(r["nt"]), int(r["nr"])) and int(r["n_null"]) == 9999,
            "Invalid visit pairing",
        )
        require(
            abs(float(r["local_d"]) - float(r["trial_d"])) < 0.1 * float(r["trial_d"]),
            "Lost local period",
        )
    for degree in ("1", "2"):
        a, b = [float(r["separate_ratio"]) for r in read(out, "cd_scales") if r["order"] == degree]
        np.testing.assert_allclose(a, b, rtol=1.0e-5)
    for r in read(out, "cd_check"):
        require(int(r["nt"]) == 16 and int(r["n_sim"]) == 9999, "Known velocity control")
        require(0.2 < float(r["expected_mas"]) < 0.25, "RV to astrometry conversion")


def orbital_checks(out):
    for key, n in {
        "reference_sets": 48,
        "reference_fits": 10,
        "reference_draws": 256,
        "reference_splits": 50,
        "harmonics": 24,
        "mode_comparison": 48,
        "integrated": 16,
        "integrated_eccentric": 32,
        "correlation": 160,
        "fitted_visits": 448,
        "predictive_noise": 252,
        "predictive_models": 4,
        "predictive_search": 28,
        "j1726_field_checks": 31,
        "j1726_field_flux": 6,
        "j1726_vhs": 2,
        "long_physics": 72,
        "j1726_visits": 46,
        "j1726_checks": 27,
        "pair_checks": 15,
        "cd_check": 6,
        "cd_scales": 4,
        "vb10": 3,
    }.items():
        require(len(read(out, key)) == n, "Unexpected size of " + key)
    for r in read(out, "paired_search"):
        require(int(r["n_null"]) == 99999, "Check high precision calculation")
    groups = {}
    for r in read(out, "fitted_visits"):
        key = r["source_id"], r["variant"]
        v = groups.setdefault(key, [set(), 0.0])
        require(r["transit_id"] not in v[0], "Duplicate visit")
        v[0].add(r["transit_id"])
        a = float(r["null_residual_mas"])
        b = float(r["residual_mas"])
        require(abs(a - b - float(r["projected_orbit_mas"])) < 2.0e-7, "Projected residuals")
        require(
            abs((a * a - b * b) / float(r["sigma_mas"]) ** 2 - float(r["gain"])) < 1.0e-6,
            "Gain check",
        )
        v[1] += float(r["gain"])
    for key, value in groups.items():
        if key[1] == "nominal":
            r = keyed(out, "followup_details")[key[0]]
            np.testing.assert_allclose(value[1], float(r["gain"]), rtol=1.0e-6)
    white = {}
    for key in ["integrated", "integrated_eccentric"]:
        for r in read(out, key):
            for k in ["astrometry_ratio", "joint_ratio", "relative_rv"]:
                require(
                    0 < float(r[k]) < np.inf and 0 <= float(r[k + "_se"]) < np.inf,
                    "Invalid integrated ratio",
                )
            require(
                0 < float(r["local_fraction"]) < 1 and 0 < float(r["long_fraction"]) < 1,
                "Period fractions",
            )
            if key == "integrated":
                white[r["variant"], r["noise_scale"], r["mass_prior"]] = float(r["joint_ratio"])
    model = {}
    for r in read(out, "correlation"):
        key = (r["source_id"], r["variant"], r["noise_scale"], r["mass_prior"])
        model.setdefault(key, []).append(r)
        if r["source_id"] == WIDE and r["rho"] == "0":
            np.testing.assert_allclose(float(r["ratio"]), white[key[1:]], rtol=1.0e-6)
        if r["rho"] == "0":
            np.testing.assert_allclose(float(r["gain_at_period"]), groups[key[:2]][1], rtol=1.0e-6)
    require(len(model) == 16, "Covariance marginalisations")
    for rows in model.values():
        ave = [r for r in rows if r["average"] == "True"]
        single = [r for r in rows if r["average"] == "False"]
        require(len(single) == 9 and len(ave) == 1, "Covariance matrix family")
        for col in ("prior_weight", "null_weight", "alternative_weight"):
            require(abs(sum(float(r[col]) for r in single) - 1) < 1.0e-7, "Covariance weights")
        value = sum(float(r["null_weight"]) * float(r["ratio"]) for r in single)
        np.testing.assert_allclose(value, float(ave[0]["ratio"]), rtol=1.0e-7)


def status(out, raw=None):
    summary = json.loads((out / "summary.json").read_text())
    n0 = summary["n_null"]
    require(n0 == 9999, "This validation is for the published simulation counts")
    target = keyed(out, "targets")
    visits = keyed(out, "visits")
    survey = keyed(out, "survey")
    marks = keyed(out, "constrained")
    tests = keyed(out, "constrained_all")
    frozen = {sid for batch in batches().values() for sid in batch}
    require(target.keys() == visits.keys() and target.keys() <= frozen, "IDs disagree")
    require(
        len(target) == len(read(out, "targets")) == summary["n_targets"] == 115, "Bad target count"
    )
    require(Counter(r["state"] for r in visits.values()) == summary["states"], "Bad exclusions")
    require(
        sum(r["pair_check"] == "consistent" for r in target.values()) == summary["pair_consistent"],
        "Pair checks",
    )
    require(
        {k for k, v in visits.items() if v["state"] == "search"} == set(survey), "Bad search subset"
    )
    require(len(survey) == summary["n_search"] == 81, "Missing survey sources")
    systems = {
        target[s]["ucdc_system"] or min(int(s), int(target[s]["companion_id"])) for s in survey
    }
    require(len(systems) == summary["n_systems"] == 68, "Bad count of systems")
    require(
        sum(int(r["visits"]) for r in survey.values()) == summary["transits"] == 5123,
        "Transit count",
    )
    require(sum(int(r["ccd"]) for r in survey.values()) == summary["ccd"] == 44501, "CCD count")
    require(len(tests) == 75 and tests.keys() <= survey.keys(), "Bad limited sample")
    require(
        len(marks) == 7 and all(tests[k] == v for k, v in marks.items()),
        "Inconsistent benchmark data",
    )
    require(
        len(read(out, "crossmatch")) == 598 and len(read(out, "dynamical_screen")) == 12,
        "Missing catalogue rows",
    )
    for name in sorted(out.glob("*.csv")):
        with name.open(newline="") as fh:
            for i, r in enumerate(csv.DictReader(fh, strict=True), 2):
                require(None not in r and None not in r.values(), f"Malformed {name} line {i}")
                for col in (
                    "source_id",
                    "source_id_secondary",
                    "companion_id",
                    "dr3_id",
                    "dr3_source_id",
                    "transit_id",
                    "target_id",
                    "reference_id",
                    "id1",
                    "id2",
                ):
                    if r.get(col):
                        require(
                            r[col].isdigit() and 0 < int(r[col]) < 2 ** 63,
                            f"Bad {col} in {name} line {i}",
                        )
    for r in survey.values():
        require(1 <= float(r["day"]) <= 300 and int(r["visits"]) >= 20, "Invalid peak")
        require(float(r["span_days"]) >= 900 and int(r["blocks7"]) >= 12, "Bad baseline")
        c = np.array([float(r[k]) for k in ("cos_E", "sin_E", "cos_N", "sin_N")])
        np.testing.assert_allclose(
            np.linalg.svd(c.reshape(2, 2), compute_uv=False)[0], float(r["alpha_mas"]), rtol=1e-8
        )
    peaks = read(out, "peaks")
    require(len(peaks) == 5 * len(survey), "Wrong number of peaks")
    for sid in survey:
        rows = [r for r in peaks if r["source_id"] == sid]
        require([int(r["rank"]) for r in rows] == [1, 2, 3, 4, 5], "Peak ranks")
        require(np.all(np.diff([float(r["grid_score"]) for r in rows]) <= 0), "Peak order")
    for sid, r in tests.items():
        cap = min(13.0, 0.3 * float(r["host_mj"]))
        plx = float(target[sid]["parallax_mas"])
        lim = reflex(float(r["grid_day"]), cap, float(r["host_mj"]), plx)
        np.testing.assert_allclose(
            min(lim, float(r["free_alpha_mas"])), float(r["alpha_mas"]), rtol=1e-8
        )
        require(float(r["scale_mj"]) <= cap + 1e-7, "Limit exceeded")
    for r in list(survey.values()) + list(tests.values()) + read(out, "longer"):
        for k in ("wild", "gaussian"):
            p = float(r[k + "_fap"])
            q = float(r[k + "_all"])
            require(1 / (n0 + 1) <= p <= q <= 1, "Invalid tail hierarchy")
            if r.get(k + "_bench"):
                require(p <= float(r[k + "_bench"]) <= q, "Benchmark tail hierarchy")
            require(abs(round(q * (n0 + 1)) - q * (n0 + 1)) < 1e-7, "Tail resolution")
    require(max(marks, key=lambda k: float(marks[k]["score"])) == WIDE, "Check leading benchmark")
    require(
        not any(max(float(r["wild_all"]), float(r["gaussian_all"])) < 0.01 for r in tests.values()),
        "Check limited detections",
    )
    require(
        max(survey, key=lambda k: float(survey[k]["grid_score"])) == DENIS, "Check binary control"
    )
    for name, n, size in [
        ("recovery", 512, 7 * 2 * len(MASSES) * len(PERIODS)),
        ("population", 256, 5418),
    ]:
        rows = read(out, name)
        require(len(rows) == size, "Incomplete recovery table")
        require(
            len({(r["source_id"], r["noise"], r["period_d"], r["moon_mj"]) for r in rows})
            == len(rows),
            "Repeated injection",
        )
        for r in rows:
            require(int(r["n"]) == n, "Wrong injection count")
            for prefix in ("", "capped_"):
                if name == "population" and prefix and r["within_cap"] == "False":
                    require(
                        all(not r[prefix + k] for k in ("fraction", "correct", "lo95", "hi95")),
                        "Out-of-range injection",
                    )
                    continue
                hits = int(r[prefix + "correct"])
                frac = float(r[prefix + "fraction"])
                require(0 <= hits <= n and abs(hits / n - frac) < 1e-9, "Bad recovery percentage")
                if prefix + "hits" in r:
                    require(hits <= int(r[prefix + "hits"]) <= n, "Invalid hit count")
                if prefix + "lo95" in r:
                    require(
                        float(r[prefix + "lo95"]) <= frac + 1e-9
                        and frac <= float(r[prefix + "hi95"]) + 1e-9,
                        "Wilson interval",
                    )
    checkset = [
        r
        for r in read(out, "recovery")
        if float(r["moon_mj"]) == 1 and float(r["period_d"]) == 100 and r["noise"] == "wild"
    ]
    require(
        sum(int(r["n"]) for r in checkset) == 3584
        and sum(int(r["capped_correct"]) for r in checkset) == 0,
        "100 d sensitivity",
    )
    stars = read(out, "control_stars")
    require(len({r["source_id"] for r in stars}) == 160, "Comparison sample")
    require(
        len(read(out, "field_search")) == 16 and len(read(out, "paired_search")) == 28,
        "Field reduction count",
    )
    require(len(read(out, "paired_folds")) == 20, "Blind time splits")
    for r in read(out, "paired_models"):
        for k in ("wild", "gaussian"):
            require(
                float(r[k + "_bench"])
                <= float(r[k + "_minp"])
                <= float(r[k + "_bonferroni"]) + 1e-12,
                "Model family correction",
            )
    require(
        len(read(out, "rv_fixed")) == 32 and len(read(out, "rv_predictive")) == 32, "RV sensitivity"
    )
    require(len(read(out, "photometry")) == 22, "Photometry tests")
    extras = audit_extra(out, target)
    combined = global_search(out)
    ledger = memberships(out)
    orbital_checks(out)
    physical_checks(out)
    from source_list import assemble, pair_catalogue
    from transit_series import validate as check_transits
    from verify_pairs import check as check_paired_orbits

    joined = read(out, "all_sources")
    require(len(joined) == len({r["source_id"] for r in joined}) == 188, "Combined ledger")
    for t, expected in zip(joined, assemble(out)):
        require(t == {k: str(v) for k, v in expected.items()}, "Combined data fields")
        if t["cohort"] == "control" or t["state"] != "search":
            require(not t["expanded_grid_day"], "Excluded trial in main sample")
        if t["expanded_grid_day"]:
            require(t["host_mj"] and t["state"] == "search", "Individual mass model")
    sample = keyed(out, "searched")
    use = {r["source_id"]: r for r in joined if r["cohort"] != "control" and r["state"] == "search"}
    require(
        set(use) == set(sample) and len(use) == len(read(out, "searched")) == 132,
        "Search reading list",
    )
    require(
        sum(int(r["visits"]) for r in use.values()) == 7694
        and sum(int(r["ccd"]) for r in use.values()) == 66948
        and sum(r["gaia_pair"] == "True" for r in use.values()) == 60,
        "Observational counts",
    )
    for sid, r in sample.items():
        require(all(use[sid][k] == v for k, v in r.items()), "Compact data fields")
    pairs = read(out, "gaia_pairs")
    expected = [{k: str(v) for k, v in p.items()} for p in pair_catalogue(list(use.values()))]
    require(pairs == expected and len(pairs) == 45, "Resolved Gaia pair table")
    seen = [r[f"source_id_{i}"] for r in pairs for i in (1, 2) if r[f"test_{i}"]]
    require(
        len(seen) == len(set(seen)) == 60
        and set(seen) == {sid for sid, r in use.items() if r["gaia_pair"] == "True"},
        "Pair member list",
    )
    require(
        Counter(r["test"] for r in use.values()) == {"expanded": 126, "open": 6}, "Target tests"
    )
    article = (out / "explorer.html").read_text()
    embedded = json.loads(article.split('type="application/json">')[1].split("</script>")[0])
    require(embedded == payload(out), "Rebuild the explorer")
    for name in [
        "overview",
        "signals",
        "long_periods",
        "sensitivity",
        "wide_component",
        "visit_correlations",
        "j1726",
        "j1726_field",
    ]:
        for suff, prefix in [("png", b"\x89PNG"), ("pdf", b"%PDF")]:
            f = out / (name + "." + suff)
            require(
                f.stat().st_size > 5000 and f.read_bytes().startswith(prefix),
                f"Missing graphic {f}",
            )
    n_resp, n_rows = provenance(out, raw)
    return dict(
        verified_responses=n_resp,
        rows_in_responses=n_rows,
        checked_raw_bytes=raw is not None,
        combined=combined,
        additional=extras,
        further_pairs=check_additional(out),
        unified=check_unified(out),
        pair_search=check_paired_orbits(out, raw, validate_pool),
        membership=ledger,
        transit_series=check_transits(out),
        optimal=check_optimal(out),
        windows=check_windows(out),
        shapes=check_shapes(out),
        evidence=check_evidence(out),
        eccentric=check_eccentric(out),
        eccentric_diagnostics=check_eccentric_diagnostics(out),
        eccentric_splits=check_eccentric_splits(out),
        forecast=check_forecast(out),
        scales=check_scales(out),
        expanded_recovery=check_expanded_recovery(out),
        joint=check_resolved(out),
        sips=check_sips(out),
        n_main_sources=len(survey),
        n_systems=len(systems),
        n_benchmarks=len(marks),
        n_main_peaks=len(peaks),
        n_main_injection_cells=5418 + 7 * 2 * len(MASSES) * len(PERIODS),
        python=platform.python_version(),
        versions={
            k: version(k)
            for k in ["numpy", "scipy", "pandas", "matplotlib", "requests", "numba", "reportlab"]
        },
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--raw", type=Path)
    p.add_argument("--compare", type=Path)
    p.add_argument("--report", type=Path)
    args = p.parse_args()
    info = status(args.out, args.raw)
    if args.compare:
        info["reproduced_csv"] = compare(args.compare, args.out)
    result = json.dumps(info, indent=2)
    if args.report:
        args.report.write_text(result + "\n")
    print(result)


if __name__ == "__main__":
    main()
