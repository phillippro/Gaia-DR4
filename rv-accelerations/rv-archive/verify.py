"""Read-only verification of the 2026-12-24 RV archive release. Standard library only."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from review import agrees, flag, number, period_tests, trend_tests, unlabelled, wilson

ROOT = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ValueError(message)


def close(actual, expected, label):
    # Some exported diagnostics are rounded to twelve significant figures.
    require(math.isclose(number(actual), number(expected), rel_tol=2e-8, abs_tol=1e-9),
            f"{label} differs ({actual} versus {expected})")


def verify_files(root):
    manifest = (root / "SHA256SUMS").read_text(encoding="utf8").splitlines()
    entries = set()
    for line in manifest:
        digest, name = line.split("  ", 1)
        path = root / name
        require(root in path.resolve().parents and not path.is_symlink(), f"Unsafe path {name}")
        require(name not in entries, f"Duplicate checksum for {name}")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"Hash mismatch for {name}")
        entries.add(name)
    data = {str(path.relative_to(root)) for path in (root / "results").rglob("*")
            if path.is_file() and not path.name.startswith(".")}
    data.add("RV_Gaia_supervised_20261224.pdf")
    require(entries == data, f"Unexpected or missing results {entries ^ data}")


def rows(root, name, sample="observed"):
    path = root / "results" / sample / name
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "rt", newline="", encoding="utf8") as data:
        reader = csv.DictReader(data)
        require(reader.fieldnames and len(reader.fieldnames) == len(set(reader.fieldnames)),
                f"Bad header in {name}")
        out = list(reader)
    require(out, f"No rows in {name}")
    for i, row in enumerate(out, 2):
        require(None not in row and None not in row.values(), f"Bad columns in {name} line {i}")
        if "source_id" in row:
            sid = row["source_id"]
            require(sid.isascii() and sid.isdigit() and str(int(sid)) == sid
                    and 0 < int(sid) < 2**63, f"Invalid Gaia ID in {name} line {i}")
        if "confirmed" in row:
            require(not flag(row["confirmed"]), f"Unexpected confirmation in {name} line {i}")
    return out


def index(data, *fields):
    def key(row):
        return row[fields[0]] if len(fields) == 1 else tuple(row[k] for k in fields)
    result = {key(r): r for r in data}
    require(len(result) == len(data), f"Duplicate key {fields}")
    return result


def verify_observed(root):
    def load(name):
        return rows(root, name + ".csv")

    screen = index(load("screen"), "source_id")
    names = index(screen.values(), "target")
    held = index(load("holds"), "target")
    require(len(screen) == 1274 and len(held) == 4 and not held.keys() & names.keys(),
            "Unexpected coverage or held source in screen")
    require({t for t, r in held.items() if r["reason"] == "IDENTITY_HOLD"}
            == {"WASP-107", "GJ113", "GJ1125"}, "Identity holds changed")
    require(held["HD168525"]["n_Gaia"] == "11" and not flag(held["HD168525"]["fit_returned"]),
            "Visit hold changed")
    completed = len(screen) + sum(flag(r["fit_returned"]) for r in held.values())
    above = sum(number(r["half_delta_BIC"]) >= 10 for r in screen.values())
    raw_above = above + sum(r["original_score_pass"] == "True" for r in held.values())
    require((completed, above, raw_above) == (1277, 825, 826), "Fit counts changed")

    periodic, trends, unknown = set(), set(), set()
    for sid, row in screen.items():
        triggers = row["trigger"].split(" | ")
        p = period_tests(row, "RV" in triggers)
        t = trend_tests(row)
        require(t["rv_trend"] == ("TREND" in triggers), f"RV trend disagrees for {sid}")
        for name, value, target in (("joint_gaia_review", p["review"], periodic),
                                    ("dual_trend", t["dual_trend"], trends),
                                    ("unlabelled_review", unlabelled(row), unknown)):
            require(flag(row[name]) == value, f"Selection disagrees for {sid} in {name}")
            if value:
                target.add(sid)
    require((len(periodic), len(trends), len(unknown)) == (89, 111, 95), "List sizes changed")
    require(not periodic & trends, "Unexpected overlap of the two observed review lists")
    require({screen[k]["target"] for k in periodic & unknown} == {"HIP48411", "HD77065"},
            "Literature follow-up overlap changed")

    def joined(name, expected=None):
        result = index(load(name), "source_id")
        if expected is not None:
            require(result.keys() == expected, f"Membership differs for {name}")
        for sid, row in result.items():
            require(sid in screen and row["target"] == screen[sid]["target"], f"Bad join in {name}")
        return result

    per = joined("periodic", periodic)
    tr = joined("trends", trends)
    blank = joined("unlabelled", unknown)
    follow = joined("follow_up", periodic | trends)
    for sid, r in {**per, **blank}.items():
        for field in ("P_days", "rv_period_days", "half_delta_BIC", "gaia_dlogL_original_orbit"):
            close(r[field], screen[sid][field], f"{sid} {field}")
        require(0 <= number(r["ecc"]) < 1 and 0 <= number(r["inc_deg"]) <= 180, sid)
    for sid, f in follow.items():
        require(f["review"] == ("PERIOD" if sid in per else "TREND") and f["follow_up"],
                f"Follow-up mismatch for {sid}")
        if sid in per:
            close(f["period_days_if_periodic"], per[sid]["P_days"], sid)
        else:
            r = tr[sid]
            norm = math.hypot(number(r["acc_east_mas_yr2"]), number(r["acc_north_mas_yr2"]))
            close(r["acc_norm_mas_yr2"], norm, sid)
            close(f["sky_mas_per_year2"], norm, sid)
            close(f["rv_slope_mps_per_year"], r["slope_mps_year"], sid)
            close(r["trend_support"], screen[sid]["trend_score"], sid)
    require(sum(int(r["rv_count_during_gaia"]) > 0 for r in tr.values()) == 57, "RV overlap")
    require(sum(flag(r["catalog_acceleration"]) for r in tr.values()) == 24, "Catalogue flags")
    require(sum(number(r["original_orbit_minus_accel_logL"]) >= 10 for r in tr.values()) == 27,
            "Orbit and acceleration comparison")
    require(sum(r["RV_activity_warning"] == "True" for r in per.values()) == 17, "Activity flags")
    require(sum(not r["RV_activity_warning"] for r in per.values()) == 34, "Activity coverage")
    require(sum("BOUNDARY_REVIEW" in r["flags_at_original"] for r in per.values()) == 53,
            "Boundary warnings")
    require(sum("LIGHT_REVIEW" in r["flags_at_original"] for r in per.values()) == 49, "Light flags")

    lit = joined("literature")
    require(len(lit) == 10 and lit.keys() <= unknown and periodic & unknown <= lit.keys(),
            "Unexpected literature sample")
    require(sum(bool(r["reference_period_days"]) and agrees(r["fit_period_days"], r["reference_period_days"])
                for r in lit.values()) == 8, "Literature period check")
    cat = joined("catalogue_periods", {k for k, r in screen.items()
                 if "RV" in r["trigger"].split(" | ") and flag(r["has_gaia_period"])})
    for sid, r in cat.items():
        offset = number(r["rv_period_days"]) / number(r["closest_gaia_days"]) - 1
        close(100 * offset, r["offset_percent"], sid)
        require((abs(offset) < 0.05) == flag(r["within_5pct"]), sid)
    require((len(cat), sum(flag(r["within_5pct"]) for r in cat.values())) == (208, 103),
            "Catalogue period counts")
    long_orbits = joined("long_periods")
    require(len(long_orbits) == 20 and len(long_orbits.keys() & trends) == 4, "Longer periods")
    for sid, r in long_orbits.items():
        require(screen[sid]["eu_match"] == "NAME_AND_POSITION"
                and max(map(number, r["periods_days"].split(" | "))) > number(r["rv_ceiling_d"]), sid)
    return screen, held, follow


def verify_followup(root):
    split = index(rows(root, "offsets.csv"), "target")
    for t, r in split.items():
        change = number(r["split_period_days"]) / number(r["original_period_days"]) - 1
        close(change, r["period_fractional_shift"], t)
    require(len(split) == 21 and sum(number(r["split_support"]) < 10 for r in split.values()) == 7
            and sum(abs(number(r["period_fractional_shift"])) >= 0.05 for r in split.values()) == 12,
            "Offset checks changed")
    pilot = rows(root, "pilot.csv")
    index(pilot, "target", "q", "orbit")
    families = defaultdict(set)
    warned = set()
    for r in pilot:
        families[r["target"]].add(r["q"])
        if r["flags"]:
            warned.add(r["target"])
        for field in ("period_days", "mass_mjup_conditional", "inclination_deg", "eccentricity", "K_mps"):
            quantiles = [number(r[field + "_" + k]) for k in ("p16", "median", "p84")]
            require(quantiles == sorted(quantiles), f"Invalid pilot range for {r['target']}")
    require(len(pilot) == 50 and len(families) == 20 and len(warned) == 14
            and all(q == {"0", "1"} for q in families.values()), "Pilot cohort changed")

    for filename in ("hip48411.csv", "rv_followup.csv"):
        records = rows(root, filename)
        for r in records:
            values = [number(r[key]) for key in ("p025", "p16", "median", "p84", "p975")]
            require(values == sorted(values), f"Invalid posterior interval in {filename}")
        if filename == "hip48411.csv":
            hip = index(records, "case", "quantity")
            mass = hip["main", "mass_mjup"]
            require([round(number(mass[k]), 2) for k in ("p16", "median", "p84")] == [1.92, 2.16, 2.39]
                    and round(number(hip["agis", "mass_mjup"]["median"]), 2) == 2.01
                    and round(number(hip["main", "P_days"]["median"]), 2) == 402.78, "HIP48411")
        else:
            leads = index(records, "target", "case", "quantity")
            require(round(number(leads["HD204385", "split", "period_days"]["median"])) == 1422
                    and round(number(leads["HD204385", "split", "minimum_mass_mjup"]["median"]), 3)
                    == 0.282, "HD204385")


def verify_simulations(root):
    trials = rows(root, "trials.csv.gz", "simulation")
    trial_ids = index(trials, "trial")
    expected = set(range(5000)) - {2599, 4323, 4699}
    require({int(t) for t in trial_ids} == expected and len(trials) == 4997, "Unexpected trial indices")
    counts = Counter(r["schedule"] for r in trials)
    require(len(counts) == 50 and max(counts.values()) == 100, "Unexpected cadence controls")
    for r in trials:
        test = flag(r["rv_alert"])
        r.update(period_tests(r, test))
        r.update(trend_tests(r))
        r["null"] = r["period_bin"] == "null"
        r["correct"] = not r["null"] and agrees(r["original_P_days"], r["injected_days"])
        r["strict_period"] = r["review"]
        r["both_lists"] = r["review"] and r["dual_trend"]
    require(sum(r["rv_alert"] for r in trials) == 2263, "RV-led sky test count")
    accepted = [r for r in trials if flag(r["joint_optimizer"])]
    require(len(accepted) == 4946, "Optimizer warnings changed")
    samples = {"optimizer_pass": accepted, "all_returned": trials}

    def check_rates(row, k, n, low, high, fraction):
        a, b = wilson(k, n)
        for key, value in ((low, a), (high, b), (fraction, k / n)):
            close(row[key], value, key)

    # Recompute every reported stage and breakdown, including the diagnostic-only stages.
    periods = index(rows(root, "period_recovery.csv", "simulation"), "subset", "group", "bin", "stage")
    require(len(periods) == 100, "Incomplete period summary")
    for (subset, group, category, stage), ref in periods.items():
        population, _, field = group.partition("_")
        null = population == "null"
        sample = [r for r in samples[subset] if r["null"] == null
                  and (not field or r[field] == category)]
        selected = [r for r in sample if r[stage]]
        k, n = len(selected), len(sample)
        require((k, n) == (int(ref["selected"]), int(ref["denominator"])),
                f"Period counts disagree in {subset} {group} {category} {stage}")
        check_rates(ref, k, n, "Wilson_lower", "Wilson_upper", "selected_fraction")
        if not null:
            errors = [abs(number(r["fit_mjup"]) / number(r["injected_mjup"]) - 1)
                      for r in selected if r["correct"]]
            require(len(errors) == int(ref["recovered"]) == k - int(ref["wrong"]), "Recovery counts")
            close(ref["recovery_fraction"], len(errors) / n, "Recovery fraction")
            if errors:
                close(ref["median_abs_fractional_mass_error"], statistics.median(errors), "Mass error")
    trends = index(rows(root, "trend_recovery.csv", "simulation"), "sample", "group", "bin")
    require(len(trends) == 20, "Incomplete trend summary")
    for (population, group, category), ref in trends.items():
        sample = [r for r in trials if (population == "all" or r["null"] == (population == "no_orbit"))
                  and (group == "all" or r[group] == category)]
        n = len(sample)
        require(n == int(ref["n"]) == int(ref["trend_assessed"]) == int(ref["sky_evaluable"]),
                "Trend denominator changed")
        for key in ("rv_trend", "sky_pass", "dual_trend", "strict_period", "both_lists"):
            require(sum(r[key] for r in sample) == int(ref[key]), f"Trend counts differ in {key}")
        check_rates(ref, int(ref["dual_trend"]), n, "Wilson_low", "Wilson_high", "rate")

    nulls = [r for r in accepted if r["null"]]
    selected = [r for r in accepted if r["review"] and not r["null"]]
    wrong = [r for r in selected if not r["correct"]]
    false_alarms = [r for r in nulls if r["review"]]
    require((len(nulls), len(false_alarms), len(selected), len(wrong)) == (995, 1, 127, 2),
            "Period validation totals changed")
    require(all(r["noise"] == "activity" for r in wrong + false_alarms), "Activity cases changed")
    require(sum(r["dual_trend"] and r["null"] for r in trials) == 1
            and sum(r["dual_trend"] and not r["null"] for r in trials) == 200, "Trend totals changed")
    return len(nulls), len(accepted) - len(nulls), len(selected) - len(wrong)


def find_target(query, screen, held, follow):
    def norm(name):
        return "".join(name.casefold().split())
    query = norm(query)
    for name, row in held.items():
        if norm(name) == query:
            return row
    for sid, row in screen.items():
        if norm(row["target"]) == query or sid == query:
            return {"screen": row, "follow_up": follow.get(sid)}
    raise ValueError("Use an archive name or an exact DR4 source ID from screen.csv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", help="Show a target by exact archive name or DR4 ID")
    args = parser.parse_args()
    verify_files(ROOT)
    screen, held, follow = verify_observed(ROOT)
    verify_followup(ROOT)
    nulls, injected, correct = verify_simulations(ROOT)
    if args.target:
        print(json.dumps(find_target(args.target, screen, held, follow), indent=2, ensure_ascii=False))
    else:
        print(f"Verified {len(screen)} reviewable fits and {len(held)} holds.")
        print(f"Periodic 89 | trend 111 | distinct follow-ups {len(follow)} | new confirmations 0")
        print(f"Period test selected 1/{nulls} nulls and recovered {correct}/{injected} periods.")
        print("Trend test selected 1/1000 nulls and 200/3997 injections.")
        print("This checks exported diagnostics. No orbits were refitted.")


if __name__ == "__main__":
    main()
