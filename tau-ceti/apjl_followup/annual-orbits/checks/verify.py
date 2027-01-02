"""Check all sources, reported statistics, typeset figures and the manuscript.

Run from the revision root with Python 3.9+ after reproduce.py. The catalog
selection is reconstructed independently from the parent frames. Tests stop
on the first mismatch. The publication archive must be self-contained.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from importlib.metadata import version
from itertools import groupby
import json
import math
from pathlib import Path
import re
import statistics
import subprocess
import tempfile
import sys
import zipfile

import fitz
from count_words import check_abstract_length, draft_mode, readable

if not __debug__:
    raise RuntimeError("Run without -O to enable all checks")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "uniform"))
from select_stars import HOME, DATA, OUT, read, digest, dump
from counts import check_counts
from fields import compare as check_field_prefixes
from letter_table import rows as make_table

BANDS = ["<3", "3-4", "4-5", "5-6", "6-9", "9-12", "12-15", "15-18", "18+"]
EDGES = (3, 4, 5, 6, 9, 12, 15, 18)
TAU, HD = "2452378776434477184", "553480551264062848"
THRESHOLD = 192


def magnitude(g):
    return BANDS[sum(float(g) >= x for x in EDGES)]


def interval(period):
    if period == "":
        return "field"
    p = float(period)
    assert 210 <= p < 510
    return "short" if p < 310 else "year" if p < 410 else "long"


def key(v):
    return v["run"], v["band"], v["interval"]


def unique(path, column="source_id"):
    a = list(read(path))
    lookup = {r[column]: r for r in a}
    assert len(lookup) == len(a), f"Duplicate {column} in {path.name}"
    return lookup


def near(a, b, atol=1.0e-9, rtol=1.0e-10):
    assert math.isclose(float(a), float(b), abs_tol=atol, rel_tol=rtol), (a, b)


def json_data(p):
    return json.loads(p.read_text(encoding="utf-8"))


def roster_test():
    check_field_prefixes()
    catalog = json_data(DATA / "catalog_check.json")
    assert catalog["additional_order_checks"] == 1080
    assert catalog["query_count"] == (HOME / "Catalog_queries.adql").read_text().count(
        "\nSELECT "
    )
    assert digest(HOME / "Design.md") == (HOME / "Design.sha256").read_text().split()[0]
    assert [magnitude(i) for i in EDGES] == BANDS[1:]
    assert [interval(x) for x in (210, 310, 410)] == ["short", "year", "long"]
    stars = unique(OUT / "roster.tsv")
    oa = unique(DATA / "oa_parent.tsv.gz")
    field = unique(DATA / "field_parent.tsv.gz")
    nearby = unique(DATA / "nearby.tsv")
    veto = unique(DATA / "field_exclusions.tsv")
    assert len(oa) == 19569 and len(field) == 7675 and len(veto) == 234
    assert sum(not z["G"] for z in oa.values()) == 1
    assert {s: v["veto"] for s, v in field.items() if v["veto"]} == {
        s: v["reason"] for s, v in veto.items()
    }
    assert set(nearby) <= set(veto)
    part = defaultdict(list)
    for sid, v in field.items():
        if sid not in veto and v["available"].lower() == "true":
            part["reference", magnitude(v["G"]), "field"].append((int(v["random_index"]), sid))
    for run in ("main", "supp"):
        catalog = unique(DATA / ("orbits_" + run + ".csv"))
        ids = {x for x, item in oa.items() if item["run"] == run and item["G"]}
        assert ids == set(catalog)
        for sid, data in catalog.items():
            original = oa[sid]
            assert data["has_epoch_astrometry"].lower() == "true"
            near(data["phot_g_mean_mag"], original["G"], 1.0e-6)
            part[run, magnitude(data["phot_g_mean_mag"]), interval(original["period"])].append(
                (int(data["random_index"]), sid)
            )
    assert len(part) == len(list(read(OUT / "selection.tsv")))
    expect = set()
    for grp, candidates in part.items():
        assert len(set(i for i, sid in candidates)) == len(candidates)
        for order, (idx, sid) in enumerate(sorted(candidates)[:THRESHOLD], 1):
            z = stars[sid]
            assert key(z) == grp and int(z["order"]) == order and int(z["random_index"]) == idx
            assert z["veto"] == "" and z["available"].lower() == "true"
            if grp[0] == "reference":
                assert sid not in oa and sid not in nearby
                near(z["G"], field[sid]["G"])
            else:
                assert sid in oa
                for k in (
                    "G",
                    "period",
                    "eccentricity",
                    "t_periastron",
                    "a_thiele_innes",
                    "b_thiele_innes",
                    "f_thiele_innes",
                    "g_thiele_innes",
                    "semi_major_axis",
                    "semi_major_axis_error",
                ):
                    near(oa[sid][k], z[k])
            assert sid not in expect
            expect.add(sid)
    assert expect == set(stars) and len(stars) == 4820
    assert Counter(v["run"] for v in stars.values()) == dict(
        reference=1697, supp=221, main=2902
    )
    assert TAU not in stars and key(stars[HD]) == ("supp", "4-5", "year")
    assert len(set(stars) & set(nearby)) == 3
    assert len({v["random_index"] for v in stars.values()}) == 4820
    return stars


def dense_check(stars, samples, path):
    """Compare block whitening with full covariance fits for the bright result and HD 33564."""
    sys.path.insert(0, str(ROOT / "community"))
    from gaia_al import block_covariance, load_visits
    from published import diagnose

    targets = set(unique(path / "bright31.tsv")) | {HD}
    assert len(targets) == 32 and set(samples) == targets
    offsets = unique(path / "fields_by_G.tsv", "band")
    expected = unique(path / "orbits.tsv")
    errors = defaultdict(float)
    signed = []
    for sid in sorted(targets):
        v = load_visits(samples[sid])
        item = stars[sid]
        reference = float(offsets[item["band"]]["median"])
        for prefix, covariance in [("", None), ("rho50_", block_covariance(v, 0.5))]:
            test = diagnose(v, item, reference, covariance)
            compare = {
                "C": test["C_W"],
                "scale": test["s_original"],
                "free_scale": test["s_free"],
                "slope": test["fixed_subtraction_test"]["delta_s"] / reference,
            }
            for k, value in compare.items():
                target = float(expected[sid][prefix + k])
                near(target, value, 1e-8, 1e-8)
                errors[prefix + k] = max(errors[prefix + k], abs(value - target))
            if prefix and sid != HD:
                signed.append(test["C_W"] > 0)
    assert len(signed) == 31 and sum(signed) == 29
    return {
        "bright_central": len(signed),
        "positive_at_rho_0.5": sum(signed),
        "additional_HD33564": True,
        "maximum_differences": dict(errors),
    }


def rotated_check(stars, samples, orbits):
    """Compare the residual AL constant with the visit-specific rotated ellipse."""
    import numpy as np
    from projection import design, projection, residual

    counts = Counter()
    positive = Counter()
    differences = []
    for sid, rows in samples.items():
        # Keep p_ac in the same epoch order as the orbit and the design columns.
        rows = sorted(rows, key=lambda row: float(row["t_day"]))
        visit = design(rows)
        orbit = projection(visit, stars[sid])
        rotated = -np.array([float(row["p_ac"]) for row in rows])
        sigma = visit.sigma[:, None]
        tracks = np.column_stack((orbit, -np.ones(len(rows)), rotated))
        rem = residual(visit.X / sigma, tracks / sigma)
        unit = rem / np.linalg.norm(rem, axis=0)
        fixed, measured = unit[:, 0] @ unit[:, 1:]
        near(fixed, orbits[sid]["C"], 1e-10)
        assert fixed * measured > 0, sid
        differences.append(float(abs(measured - fixed)))
        band = orbits[sid]["band"]
        counts[band] += 1
        positive[band] += int(measured > 0)
    assert counts == {"<3": 14, "3-4": 17, "4-5": 18}
    assert positive == {"<3": 14, "3-4": 15, "4-5": 9}
    assert max(differences) < 0.002
    return dict(n=dict(counts), positive=dict(positive), changed_signs=0,
                max_absolute_change=max(differences))


def coverage_test(stars):
    counts = check_counts()
    raw = json_data(DATA / "raw_sha256.json")
    packets = [v for k in ("field", "orbit") for v in read(DATA / f"{k}_packet_map.tsv")]
    assert len(packets) == len(stars) and set(v["source_id"] for v in packets) == set(stars)
    assert {r["packet"] for r in packets} == set(raw)
    assert all(re.fullmatch(r"[0-9a-f]{64}", h) for h in raw.values())
    actual = unique(OUT / "coverage.tsv")
    assert set(stars) == set(counts) == set(actual)
    for sid, v in actual.items():
        assert key(v) == key(stars[sid])
        assert (
            int(v["accepted"])
            == int(v["nominal"])
            == int(counts[sid]["astrometric_n_good_obs_al"])
        )
        assert int(v["count_delta"]) == 0
        if int(v["visits"]) < 20:
            assert v["status"] == "visits"
        elif int(v["groups"]) < 10:
            assert v["status"] == "groups"
        else:
            assert v["status"] in ("ok", "rank")
    used = {s for s in actual if actual[s]["status"] == "ok"}
    ledger = json_data(OUT / "totals.json")["ledger"]
    assert (
        Counter(r["status"] for r in actual.values())
        == ledger["status"]
        == {"ok": 4715, "visits": 105}
    )
    assert ledger["accepted"] == sum(int(z["accepted"]) for z in actual.values()) == 3377082
    assert sum(int(actual[k]["ccd"]) for k in used) == 3363775
    assert sum(int(actual[k]["visits"]) for k in used) == 382807
    assert ledger["drawn"] == len(stars) and ledger["status"]["ok"] == len(used)
    assert ledger["amended"] == sum(v["roster_ccd"] != v["nominal"] for v in actual.values())
    bycell = defaultdict(Counter)
    for v in actual.values():
        bycell[key(v)][v["status"]] += 1
    flow = list(read(OUT / "flow.tsv"))
    assert len(flow) == len(bycell)
    for v in flow:
        status = bycell[key(v)]
        assert sum(status.values()) == int(v["drawn"])
        for a, b in [
            ("visits", "under20"),
            ("groups", "under10"),
            ("rank", "rank"),
            ("ok", "used"),
        ]:
            assert status[a] == int(v[b])
    print("All selected stars checked against the single-source counts.")
    # Retain only the bright central orbits for the two projection checks.
    orbits = {v["source_id"]: v for v in read(OUT / "orbits.tsv")
              if v["interval"] == "year" and float(v["G"]) < 5}
    targets = set(unique(OUT / "bright31.tsv")) | {HD}
    samples = {}
    seen = set()
    for sid, rows in groupby(read(DATA / "visits.tsv.gz"), lambda v: v["source_id"]):
        group = list(rows)
        assert sid not in seen and sid in used
        seen.add(sid)
        cov = actual[sid]
        if sid in orbits:
            samples[sid] = group
        assert len({r["transit_id"] for r in group}) == len(group) == int(cov["visits"])
        assert len({r["group"] for r in group}) == int(cov["groups"])
        for name in ("ccd", "gate4", "saturated"):
            assert sum(int(r[name]) for r in group) == int(cov[name])
        assert all(5 <= int(v["ccd"]) <= 9 and float(v["sigma_uas"]) > 0 for v in group)
        if len(seen) % 1000 == 0:
            print("Visit records verified for", len(seen), "sources")
    assert seen == used
    assert set(samples) == set(orbits) and targets <= set(samples)
    dense = dense_check(stars, {sid: samples[sid] for sid in targets}, OUT)
    dense["rotated_parallax"] = rotated_check(stars, samples, orbits)
    return used, ledger, len(raw), dense


def descriptive_test(used):
    fields = unique(OUT / "field.tsv")
    orbits = unique(OUT / "orbits.tsv")
    shifts = unique(OUT / "changes.tsv")
    alt = unique(OUT / "track_checks.tsv")
    assert not set(orbits) & set(fields) and set(orbits) | set(fields) == used
    assert len(fields) == 1592 and set(orbits) == set(shifts) == set(alt)
    assert Counter(z["interval"] for z in orbits.values()) == {
        "short": 1036,
        "year": 1084,
        "long": 1003,
    }
    ref = unique(OUT / "fields_by_G.tsv", "band")
    assert list(ref) == BANDS
    f = Counter(v["band"] for v in fields.values())
    assert [f[k] for k in BANDS] == [107, 188, 191, 192, 192, 192, 192, 191, 147]
    for k, r in ref.items():
        sub = [v for v in fields.values() if v["band"] == k]
        assert len(sub) == int(r["n"])
        near(r["median"], statistics.median(float(z["offset"]) for z in sub))
        near(r["contrast"], statistics.median(float(z["contrast"]) for z in sub))
        if k in BANDS[3:]:
            assert float(r["low"]) <= 0 <= float(r["high"])
    assert float(ref["<3"]["high"]) < 0 and float(ref["3-4"]["high"]) < 0
    assert float(ref["4-5"]["low"]) > 0
    assert [round(float(ref[k]["median"]), 1) for k in BANDS[:3]] == [-526.5, -88.3, 15.2]
    cube = defaultdict(list)
    for s, v in orbits.items():
        cube[key(v)].append(v)
        c = float(v["C"])
        assert -1 <= c <= 1
        near(v["power"], c * c)
        near(alt[s]["C"], c, 1.0e-8)
        delta = float(ref[v["band"]]["median"]) * float(v["slope"])
        near(shifts[s]["delta_s"], delta)
        near(alt[s]["direct_change"], delta, 1.0e-7)
    bycell = list(read(OUT / "orbits_by_G.tsv"))
    assert set(cube) == {key(v) for v in bycell} and len(cube) == len(bycell)
    for v in bycell:
        j = cube[key(v)]
        c = [float(z["C"]) for z in j]
        assert len(c) == int(v["n"]) and sum(v > 0 for v in c) == int(v["positive"])
        near(statistics.median(c), v["C"])
        near(statistics.median(map(abs, c)), v["abs_C"])
    bright = unique(OUT / "bright31.tsv")
    assert set(bright) == {
        s for s, v in orbits.items() if v["interval"] == "year" and float(v["G"]) < 4
    }
    assert len(bright) == 31 and HD in orbits

    def count(z):
        return sum(float(orbits[s]["C"]) > 0 for s in z), len(z)

    assert count(bright) == (29, 31)
    assert count([s for s in bright if float(bright[s]["G"]) < 3.81]) == (28, 28)
    assert count([s for s in bright if float(bright[s]["q"]) < 5]) == (26, 26)
    assert count([s for s in bright if not int(bright[s]["named_in_K26"])]) == (26, 28)
    for s in bright:
        c = float(orbits[s]["C"])
        assert all(float(orbits[s][k]) * c > 0 for k in ("equal_C", "rho50_C"))
        assert all(float(alt[s][k]) * c > 0 for k in ("color_C", "field_contrast_C"))
    transition = [v["source_id"] for v in cube["supp", "4-5", "year"]]
    assert count(transition) == (9, 18)
    pct = lambda ids: 100 * statistics.median(abs(float(shifts[s]["delta_s"])) for s in ids)
    near(pct(transition), 0.681716928, 1.0e-5)
    near(pct(bright), 38.246210, 1.0e-5)
    intermediate = [z["source_id"] for z in cube["main", "9-12", "year"]]
    assert count(intermediate) == (121, 192)
    lower = [s for s in intermediate if float(orbits[s]["q"]) < 5]
    higher = [s for s in intermediate if float(orbits[s]["q"]) >= 5]
    assert count(lower) == (18, 24) and count(higher) == (103, 168)
    narrow = lambda seq: [s for s in seq if 350 <= float(orbits[s]["period"]) < 380]
    assert count(narrow(lower)) == (14, 16) and count(narrow(higher)) == (24, 42)
    assert round(pct(intermediate), 2) == 0.03 and round(pct(lower), 2) == 0.26
    assert round(float(ref["9-12"]["median"]), 2) == 0.41
    gradient = json_data(OUT / "gradient.json")
    near(gradient["below4_line"]["median_percent"], 75.437029, 1.0e-5)
    assert gradient["below4_line"]["same_direction"] == 29
    lost = unique(OUT / "attrition_bounds.tsv", "band")
    assert [round(float(lost["<3"][k])) for k in ["lower_possible", "upper_possible"]] == [
        -689,
        -405,
    ]
    assert float(lost["3-4"]["upper_possible"]) < 0 < float(lost["4-5"]["lower_possible"])
    sky = json_data(OUT / "sky_check.json")
    assert sky["regions_positive_majority"] == 12
    assert sky["bin_reductions"] == sky["line_reductions"] == [29, 29]
    assert [round(x) for x in sky["bin_percent"] + sky["line_percent"]] == [36, 41, 75, 77]
    totals = json_data(OUT / "totals.json")
    assert totals["max_identity_error"] < 1e-9
    assert [
        totals["bright_field"][name] for name in ("n", "visits", "ccd", "gate4", "saturated")
    ] == [295, 17932, 157346, 157346, 157331]
    assert totals["orbit"]["n"] == len(orbits) and totals["field"]["n"] == len(fields)
    checks = json_data(OUT / "track_checks.json")
    near(1 - checks["circle"][1], totals["geometry"]["annual"][1], 1.0e-8)
    assert checks["n"] == len(orbits) and checks["visits"] == sum(
        totals[k]["visits"] for k in ["field", "orbit"]
    )
    assert checks["C_error"] < 1e-8 and checks["scale_error"] < 1e-7
    rotated = statistics.median(float(alt[s]["rotated_median"]) for s in bright)
    assert round(rotated, 3) == 0.908
    near(rotated, checks["positive_controls"]["below4"]["rotated_median"]["abs_median"])
    return totals, checks


def model_check():
    """Match the alternative fits source by source against the primary and the second solver."""
    primary = {**unique(OUT / "field.tsv"), **unique(OUT / "orbits.tsv")}
    secondary = unique(OUT / "track_checks.tsv")
    models = ("primary", "colour", "field_contrast", "both")
    fields = {(a["band"], a["model"]): a for a in read(OUT / "nuisance_field.tsv")}
    assert len(fields) == len(BANDS) * len(models)
    bright = unique(OUT / "bright31.tsv")
    offsets = defaultdict(list)
    response = defaultdict(list)
    seen = set()
    for v in read(OUT / "nuisance_stars.tsv.gz"):
        s, m = v["source_id"], v["model"]
        assert (s, m) not in seen and s in primary and m in models
        seen.add((s, m))
        r = primary[s]
        assert key(r) == key(v)
        j = v["band"], m
        near(fields[j]["median"], v["b_reference"])
        if v["run"] == "reference":
            offsets[j].append(float(v["offset"]))
            if m == "primary":
                near(v["offset"], r["offset"], 1e-5)
        else:
            near(v["delta_s"], float(v["slope"]) * float(v["b_reference"]), 1e-9)
            if m == "primary":
                near(v["C"], r["C"], 1e-9)
            elif m in ("colour", "field_contrast"):
                near(
                    v["C"],
                    secondary[s]["color_C" if m == "colour" else "field_contrast_C"],
                    1e-8,
                )
            if s in bright:
                assert float(v["C"]) * float(r["C"]) > 0
                response[m].append(abs(float(v["delta_s"])))
    assert len(seen) == len(models) * len(primary)
    for (k, m), z in fields.items():
        a = offsets[k, m]
        assert int(z["n"]) == len(a)
        near(z["median"], statistics.median(a))
        if k in BANDS[:2]:
            assert float(z["high"]) < 0
        elif k == "4-5":
            assert float(z["low"]) > 0
        else:
            assert float(z["low"]) <= 0 <= float(z["high"])
    summary = {m: 100 * statistics.median(response[m]) for m in models}
    assert [round(summary[m]) for m in models] == [38, 19, 25, 25]
    trials = {z["model"]: z for z in read(OUT / "nuisance_orbits.tsv") if z["band"] == "<4"}
    for m in models:
        assert len(response[m]) == 31 and int(trials[m]["sign_changes"]) == 0
        near(trials[m]["median_absolute_percent"], summary[m])
    return summary


def case_test():
    cases = json_data(OUT / "cases.json")
    example = json_data(OUT / "worked_example.json")
    tau = cases["tau"]
    hd = cases["hd"]
    assert tau["coverage"]["source_id"] == TAU and hd["coverage"]["source_id"] == HD
    coverage = tau["coverage"]
    assert coverage["gate4"] == coverage["ccd"] == coverage["saturated"] == 522
    visits = list(read(OUT / "tau_visits.tsv"))
    assert sum(int(v["ccd"]) for v in visits) == coverage["ccd"]
    assert all(int(v["saturated"]) == int(v["ccd"]) for v in visits)
    near(tau["precision"]["C"], example["cosine"])
    near(tau["precision"]["power"], example["nested_fit_power_removed"])
    near(example["s_fixed_subtraction"], 0.585667754, 1e-8)
    # Reconstruct the standard error of the fixed-track coefficient using
    # the weighted rms and the per-visit uncertainties (separate solver).
    sigmas = [float(v["sigma_uas"]) for v in visits]
    scale = tau["intercept"]["G_noise"] / statistics.median(sigmas)
    sky_rms = tau["template_rms"]["precision"]["sky"]
    se = scale / (sky_rms * math.sqrt(sum(s ** -2 for s in sigmas)))
    field = [float(v["offset"]) for v in read(OUT / "field.tsv") if v["band"] == "3-4"]
    offset = statistics.median(field)
    mu = offset * tau["precision"]["slope"] / se
    z = statistics.NormalDist().inv_cdf(0.975)
    shifted = statistics.NormalDist(mu, 1.0)
    tail = shifted.cdf(-z) + (1.0 - shifted.cdf(z))
    null = example["idealized_one_track_null"]
    wrong = null["subtract_b_when_true_offset_zero"]
    near(null["no_shift"]["two_sided_tail"], 0.05)
    near(null["subtract_b_when_true_offset_b"]["two_sided_tail"], 0.05)
    near(offset, example["bin_offset_uas"])
    near(mu, wrong["mean_standard_score"])
    near(tail, wrong["two_sided_tail"])
    assert (round(offset, 1), round(mu, 2), round(100 * tail, 1)) == (-88.3, -1.51, 32.5)
    near(
        tau["template_rms"]["precision"]["sky"] * (1 - example["power_removed"]) ** 0.5,
        tau["template_rms"]["precision"]["intercept"],
    )
    assert [
        round(tau["template_rms"]["precision"][k])
        for k in ("position_motion", "sky", "intercept")
    ] == [281, 210, 136]
    assert round(tau["rv"]["minimum"], 2) == 20.63 and round(tau["rv"]["rms"], 2) == 0.90
    assert tau["season"]["per_season"]["minimum"] > 18.2
    assert abs(tau["all_exposures"]["rms"] - tau["rv"]["rms"]) < 0.001
    assert tau["rv"]["exposures"] == 2077 and tau["rv"]["n"] == 113
    assert round(hd["rv"]["B"]) == 250 and round(hd["rv"]["se"]) == 23
    assert round(tau["intercept"]["K"], 2) == 0.21 and round(hd["intercept"]["K"]) == 238
    for name, sid, n in (("tau", TAU, [59, 71, 113]), ("hd", HD, [94, 153, 15])):
        r = cases[name]
        assert r["intercept"]["psd_check"] and r["baseline"]["psd_check"]
        assert [r["intercept"][k + "_N"] for k in "GHV"] == n
        data = list(read(OUT / f"{name}_intercept_data.tsv"))
        assert [sum(w["block"] == k for w in data) for k in "GHV"] == n
        assert len(unique(OUT / f"{name}_visits.tsv", "transit_id")) == n[0]
        assert len(list(read(OUT / f"{name}_intercept_curve.tsv"))) == 401
    official = unique(OUT / "orbits.tsv")[HD]
    for k in ("C", "scale", "free_scale", "offset"):
        near(hd["precision"][k], official[k], 1.0e-6)
    return {
        "tau_ccds_with_saturated_samples_removed": coverage["saturated"],
        "tau_C_W": tau["precision"]["C"],
        "tau_power_removed": example["power_removed"],
        "tau_noise_only_fixed_track": {
            "signed_shift_standard_errors": mu,
            "nominal_two_sided_size": 0.05,
            "rejection_probability_after_fixed_subtraction": tail,
        },
        "tau_RV_min_rms": tau["rv"]["minimum"],
        "tau_RV_observed_rms": tau["rv"]["rms"],
        "HD33564_C_W": hd["precision"]["C"],
    }


def extension_checks():
    """Verify both designs, study boundaries, mathematical invariants and fold summaries."""
    folder = ROOT / "extension"
    ext = folder / "results"
    for s in ("Protocol", "Width_check", "Selection_plan"):
        assert digest(folder / (s + ".md")) == (folder / (s + ".sha256")).read_text().split()[0]
    g = json_data(ext / "geometry.json")
    y = unique(ext / "geometry_stars.tsv")
    u = unique(OUT / "orbits.tsv")
    f = unique(OUT / "field.tsv")
    roster = unique(OUT / "roster.tsv")
    assert set(y) == set(u) and g["ideal"]["max_identity_error"] < 1.0e-12
    central = []
    sides = []
    for i, z in y.items():
        q = u[i]
        near(z["f365"], q["annual"])
        near(z["f385"], q["at385"])
        near(z["C"], q["C"])
        a, b, h, j = [float(roster[i][k + "_thiele_innes"]) for k in "abfg"]
        # Derive cos(i) using the two invariants instead of an SVD.
        x = math.hypot(a + j, b - h)
        w = math.hypot(a - j, b + h)
        ci = (x - w) / (x + w)
        guess = -math.sin(math.radians(float(roster[i]["ecl_lat"])))
        near(ci, z["ci"])
        near(z["predicted_ci"], guess)
        near(z["discrepancy"], abs(ci - guess))
        assert int(z["signed_match"]) == int(guess * ci > 0)
        if float(q["G"]) < 4:
            (central if q["interval"] == "year" else sides).append(z)
        for tag in ("365", "385"):
            assert 0 <= float(z["weak1_" + tag]) <= float(z["weak2_" + tag]) <= 1.00000001
    # Figure 1d uses the same brightness cut for all three period intervals.
    assert all(310 <= float(row["P"]) < 410 for row in central)
    assert sum(210 <= float(row["P"]) < 310 for row in sides) == 6
    assert sum(410 <= float(row["P"]) < 510 for row in sides) == 2
    for seq, n, sgn, dist in ((central, 31, 27, 0.100), (sides, 8, 3, 0.724)):
        assert len(seq) == n and sum(int(v["signed_match"]) for v in seq) == sgn
        assert round(statistics.median(float(v["discrepancy"]) for v in seq), 3) == dist
    # Each prediction uses a different sign of the same fitted orbit.
    paired_signs = {}
    for sample, seq, expected in (("310-410", central, (29, 25)), ("adjacent", sides, (6, 2))):
        positive = [row for row in seq if float(row["C"]) > 0]
        both = sum(int(row["signed_match"]) for row in positive)
        assert (len(positive), both) == expected
        paired_signs[sample] = dict(n=len(seq), positive=len(positive), both=both)
    for k, v in g["quantiles"].items():
        near(v[1], statistics.median(float(row[k]) for row in y.values()))
    assert round(100 * g["tau"]["primary"]["tau"][0], 1) == 93.3
    tau = json_data(ext / "tau_budget.json")
    near(1e6 * (1.0 - g["tau"]["used_AF4"]["year"][0]), tau["residual_ppm"], 1.0e-6)
    assert tau["max_closure"] < 1.0e-10
    near(
        tau["residual_ppm"], sum(x["allocated_ppm"] for x in tau["components"].values()), 1.0e-7
    )

    def lookup(name):
        rows = list(read(ext / (name + ".tsv")))
        tab = {(r["source_id"], r["method"]): r for r in rows}
        assert len(tab) == len(rows)
        return tab

    obs, rec = lookup("observed"), lookup("recovered")
    methods = ("sky", "free", "fixed", "calibrated", "zero", "wide", "trend")
    assert set(obs) == set(rec) == {(i, m) for i in f for m in methods}
    summary = {(r["group"], r["method"]): r for r in read(ext / "search.tsv")}
    quiet = {i for i in f if not any(int(obs[i, m]["flag"]) for m in methods)}
    groups = {k: [i for i, v in f.items() if v["band"] == k] for k in BANDS}
    groups["<4"] = groups["<3"] + groups["3-4"]
    groups["5+"] = [i for i, v in f.items() if float(v["G"]) >= 5]
    groups["all"] = list(f)
    for (i, m), r in obs.items():
        assert r["band"] == f[i]["band"] and r["region"] == f[i]["region"]
        ok = float(r["score"]) > float(r["cut05"])
        assert float(r["cut01"]) >= float(r["cut05"]) >= float(r["cut10"])
        assert int(r["flag"]) == ok and int(r["ann"]) == (ok and 310 <= float(r["peak"]) < 410)
        q = rec[i, m]
        assert int(q["year"]) == sum(int(q["a" + str(j)]) for j in range(4))
        assert int(q["year01"]) <= int(q["year"]) <= int(q["year10"]) <= 512
        assert int(q["year"]) - int(rec[i, "free"]["year"]) == int(
            q["year_gain_over_free"]
        ) - int(q["year_loss_vs_free"])
    for label, ii in groups.items():
        quiet_ids = set(ii) & quiet
        for m in methods:
            q = summary[label, m]
            assert int(q["n"]) == len(ii) and int(q["nquiet"]) == len(quiet_ids)
            for token in ("flag", "ann", "year"):
                z = rec if token == "year" else obs
                assert int(q["count_" + token]) == sum(int(z[i, m][token]) for i in ii)
            for key in ("short", "year", "long", "year01", "year10", "a0", "a1", "a2", "a3"):
                scale = 128 if key.startswith("a") else 512
                near(q[key], 100 * sum(int(rec[i, m][key]) for i in ii) / (len(ii) * scale))
            near(
                q["year_quiet"],
                100 * sum(int(rec[i, m]["year"]) for i in quiet_ids) / (len(quiet_ids) * 512),
            )
    prime = [summary["<4", m] for m in ("sky", "free", "calibrated", "zero")]
    assert [int(k["count_flag"]) for k in prime] == [12, 13, 14, 14]
    assert [int(k["count_year"]) for k in prime] == [16162, 17490, 22374, 22095]
    assert [round(float(k["year"]), 1) for k in prime] == [10.7, 11.6, 14.8, 14.6]
    for band in BANDS[2:]:
        assert all(
            float(summary[band, "sky"]["year"]) > float(summary[band, m]["year"])
            for m in ("zero", "free", "calibrated")
        )
    diff = [
        float(prime[2][k]) - float(prime[1][k])
        for k in ("year", "year01", "year10", "year_quiet")
    ]
    assert round(diff[0], 1) == 3.2 and 0 < diff[1] < 0.1 and round(diff[-1], 1) == 3.3
    omit = []
    for area in range(12):
        subset = [i for i in groups["<4"] if int(f[i]["region"]) != area]
        omit.append(
            100
            / 512
            * statistics.mean(
                int(rec[i, "calibrated"]["year"]) - int(rec[i, "free"]["year"]) for i in subset
            )
        )
    assert [round(min(omit), 1), round(max(omit), 1)] == [2.9, 3.5]
    target = lookup("target_scales")
    assert {i for i, m in target} == set(unique(OUT / "bright31.tsv")) | {TAU, HD}
    for r in target.values():
        d = float(r["D"]) * float(r["predictive_sd"]) ** 2
        near(d / (1.0 + d) * float(r["C_W"]) ** 2, r["fractional_information_loss"])
    z = target[TAU, "calibrated"]
    assert [round(float(z[k])) for k in ["offset_mean", "predictive_sd"]] == [-96, 127]
    assert round(float(z["scale"]), 3) == 0.736
    assert round(float(target[TAU, "fixed"]["scale"]), 3) == 0.562
    validation = json_data(ext / "validation.json")
    assert validation["injected_orbits"] == len(f) * 3 * 512 == 2445312
    assert (
        validation["dense_gls_comparisons"] == 9072
        and validation["max_RSS_fraction_error"] < 2.0e-10
    )
    assert validation["max_prior_error"] < 1.0e-9
    result = dict(
        primary_annual_injections=len(groups["<4"]) * 512,
        recovered=[int(k["count_year"]) for k in prime],
        gain_pp_by_tail_05_01_10_and_quiet=diff,
        leave_region_out=[min(omit), max(omit)],
        signed_inclination_agree=[27, 31],
        paired_predictions=paired_signs,
        independent_gls=validation,
        protocol_sha256=digest(folder / "Protocol.md"),
    )
    tails = lookup("tail_stars")
    assert set(tails) == {(i, m) for i in f for m in ("tail", "tail_zero")}
    tr = {(r["group"], r["method"]): r for r in read(ext / "tail_summary.tsv")}
    wf = {}
    for band in BANDS:
        for region in range(12):
            b = [float(f[i]["offset"]) for i in groups[band] if int(f[i]["region"]) != region]
            med = statistics.median(b)
            deviations = sorted(abs(z - med) for z in b)
            width = deviations[math.ceil(0.95 * (len(b) + 1)) - 1] / 1.96
            wf[band, region] = med, width
    for (i, m), r in tails.items():
        z = obs[i, "calibrated" if m == "tail" else "zero"]
        median, width = wf[f[i]["band"], int(f[i]["region"])]
        near(r["mean"], median if m == "tail" else 0.0)
        near(r["width_tail"], width)
        near(r["width_MAD"], z["sd"])
        near(r["free"], rec[i, "free"]["year"])
        near(r["primary"], rec[i, z["method"]]["year"])
        residual = abs(float(r["mean"]) - float(f[i]["offset"]))
        for k in ("MAD", "tail"):
            assert int(r["inside_" + k]) == int(residual <= 1.96 * float(r["width_" + k]))
        assert int(r["trigger"]) == int(float(r["score"]) > float(r["cut"]))
    for label, ii in groups.items():
        for m in ("tail", "tail_zero"):
            r = tr[label, m]
            assert int(r["n"]) == len(ii)
            for k in ("MAD", "tail"):
                assert int(r["n_" + k]) == sum(int(tails[i, m]["inside_" + k]) for i in ii)
            for k in ("year", "year01", "year10", "free", "primary"):
                near(r[k], 100 / 512 * statistics.mean(int(tails[i, m][k]) for i in ii))
    a, b = [tr["<4", k] for k in ("tail", "tail_zero")]
    assert (int(a["n_MAD"]), int(a["n_tail"])) == (228, 282)
    assert round(float(a["year"]), 1) == round(float(b["year"]), 1) == 13.4
    assert int(a["triggers"]) == int(b["triggers"]) == 13
    result["wider_prior_test"] = dict(
        coverage=[228, 282, 295],
        bin_median_pct=float(a["year"]),
        zero_mean_pct=float(b["year"]),
        protocol_sha256=digest(folder / "Width_check.md"),
    )
    return result


def sign_check():
    """Reconstruct the precision split, held-out priors and conditional simulation fractions."""
    folder = ROOT / "extension"
    p = folder / "results"
    w = json_data(p / "sign_selection.json")
    assert w["design_sha256"] == digest(folder / "Selection_plan.md")
    assert w["per_cadence"] == 4096 and w["seed"] == 2026123004
    obs = w["observed"]
    raw = unique(OUT / "roster.tsv")
    bright, neighbors = {}, {}
    for v in read(OUT / "orbits.tsv"):
        if float(v["G"]) >= 4:
            continue
        sid = v["source_id"]
        q = float(raw[sid]["semi_major_axis"]) / float(raw[sid]["semi_major_axis_error"])
        near(q, v["q"])
        (bright if 310 <= float(v["period"]) < 410 else neighbors)[sid] = (q, float(v["C"]))
    for label, data in [("year", bright), ("adjacent", neighbors)]:
        near(statistics.median(q for q, c in data.values()), obs[label]["median_Q"])
        for tag in ["all", "lower", "higher"]:
            z = [c for q, c in data.values() if tag == "all" or (q < 5) == (tag == "lower")]
            assert [sum(c > 0 for c in z), len(z)] == obs[label][tag]
    assert obs["year"]["lower"] == [26, 26] and obs["year"]["higher"] == [3, 5]
    assert obs["adjacent"]["higher"] == [6, 8] and obs["adjacent"]["all"] == [6, 8]
    ref = {(r["band"],r["omitted_region"]):float(r["training_median"])
           for r in read(OUT / "region_folds.tsv")}
    z = list(read(p / "sign_trials.tsv"))
    assert {r["source_id"] for r in z} == set(bright)
    assert len(z) == len({(r["source_id"], r["background"], r["arm"]) for r in z}) == 31*9
    for r in z:
        sid = r["source_id"]
        assert int(r["region"]) == (int(sid) >> 59)
        assert raw[sid]["band"] == r["band"]
        m = ref[r["band"],r["region"]]
        assert m < 0
        near(r["offset_uas"], {"zero":0., "training":m, "reversed":-m}[r["arm"]])
        assert int(r["trials"]) == 4096
        for suf in ("", "_positive"):
            assert 0 <= int(r["year"+suf]) <= int(r["symmetric"+suf]) <= int(r["peaks"+suf]) <= 4096
            assert int(r["low"+suf])+int(r["high"+suf]) == int(r["year"+suf])
            assert sum(int(r[k+suf]) for k in ("short","year","long")) <= 4096
    for b, v in w["simulations"].items():
        for bg, u in v.items():
            for arm, h in u.items():
                a = [r for r in z if (b == "<4" or r["band"] == b)
                     and r["background"] == bg and r["arm"] == arm]
                assert len(a) == {"<4":31,"<3":14,"3-4":17}[b]
                assert h["trials"] == 4096 * len(a)
                for tag in ("peaks", "symmetric", "year", "low", "high", "short", "long"):
                    counts = [(int(r[tag+"_positive"]), int(r[tag])) for r in a]
                    assert all(0<=k<=n for k,n in counts)
                    s = h[tag]
                    assert sum(k for k,n in counts) == s["k"]
                    assert sum(n for k,n in counts) == s["n"]
                    rates = [k/n for k,n in counts if n]
                    assert len(rates) == s["contributing"]
                    if rates:
                        near(statistics.mean(rates),s["mean_per_cadence"])
                        near(s["k"]/s["n"],s["fraction"])
                    else:
                        assert s["mean_per_cadence"] is None and s["fraction"] is None
    all_bright = w["simulations"]["<4"]
    for case, k, n, nstar in [("block",32,66,6), ("gaussian",4934,9915,31)]:
        sim = all_bright[case]["zero"]["year"]
        assert (sim["k"],sim["n"],sim["contributing"]) == (k,n,nstar)
    assert max(int(r["year"]) for r in z if r["arm"] == "zero" and r["background"] == "block") == 52
    assert [round(100 * all_bright["block_orbit"][j]["year"]["fraction"], 1)
            for j in ("zero", "training", "reversed")] == [50.,94.7,5.2]
    return dict(observed=obs, design_sha256=w["design_sha256"],
                trials_per_scenario=31*4096,
                selected_near_year={bg:{arm:h["year"] for arm,h in vals.items()}
                                    for bg,vals in all_bright.items()})


def guide_links(pdf, tex):
    root = "https://github.com/phillippro/Gaia-DR4/blob/"
    folder = "/tau-ceti/apjl_followup/annual-orbits/community/"
    guide = root+"main"+folder+"README.md"
    code = root+"d5b198484a9f91e3e66389aba5374dd37648b3ef"+folder+"gaia_al.py"
    anchors = ("allow-uncertainty-in-a-predicted-al-constant", "prepare-another-target")
    repo = "https://github.com/phillippro/Gaia-DR4/"
    path = "main/tau-ceti/apjl_followup/annual-orbits"
    expected = {code, guide, repo+"tree/"+path, root+path+"/output/Supporting_data.zip",
                *(guide+"#"+s for s in anchors)}
    with fitz.open(pdf) as doc:
        urls = {l["uri"] for p in doc for l in p.get_links() if l.get("uri", "").startswith(repo)}
        assert urls == expected, urls
        title = re.search(r"^\\title\{(.+?)\}",tex,re.M).group(1)
        assert doc.metadata["title"] == title
    return sorted(urls)


def pdf_test(pdf, pages=None):
    with fitz.open(pdf) as doc:
        if pages:
            assert len(doc) == pages
        text = "\n".join(page.get_text() for page in doc)
        assert len(text) > 100 and "\ufffd" not in text
        for token in (
            "Internal layout proof",
            "Layout proof",
            "incomplete acquisition",
            "Anonymous author",
            "The authors must verify",
            "SkyDex",
            "??",
            "[[",
        ):
            assert token.casefold() not in text.casefold(), (pdf.name, token)
        for page in doc:
            w, h = page.rect.width, page.rect.height
            for x0, y0, x1, y1, *_ in page.get_text("words"):
                assert x0 >= -1 and y0 >= -1 and x1 < w + 1 and y1 < h + 1, (
                    pdf.name,
                    page.number,
                    x0,
                    y0,
                    x1,
                    y1,
                )
        result = dict(pages=len(doc), sha256=digest(pdf))
    return result


def check_support(proof):
    """Compare each table to the analysis and run the small standalone check offline."""
    archive = proof / "output/Supporting_data.zip"
    subprocess.run([sys.executable, "-B", str(proof / "support/package.py"), "--check"],
                   cwd=proof, check=True)
    with tempfile.TemporaryDirectory() as work, zipfile.ZipFile(archive) as z:
        tables = {Path(name).name: z.read(name).count(b"\n") - 1
                  for name in z.namelist() if name.endswith(".tsv")}
        assert len(tables) == 11
        z.extractall(work)
        folder = Path(work) / "Gaia_AL_support"
        # Execute the local, reviewed checker on the unpacked copy after byte comparison.
        assert (folder / "check_data.py").read_bytes() == (proof / "support/check_data.py").read_bytes()
        subprocess.run([sys.executable, "-B", "check_data.py", "--projection"],
                       cwd=folder, check=True)
    return dict(sha256=digest(archive), tables=tables)


def check_extract(article, extract):
    """The reading copy must retain every printed mark and route links correctly."""
    report = pdf_test(extract)
    prefix = ("https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/"
              "apjl_followup/annual-orbits/output/pdf/Letter.pdf#page=")
    with fitz.open(article) as doc, fitz.open(extract) as copy:
        first = len(doc) - len(copy)
        assert first > 0 and doc[first].search_for("APPENDIX")
        assert copy.metadata["title"] == "Appendices A–E | " + doc.metadata["title"]
        assert len(copy.get_toc()) == 6
        assert [row[1][:2] for row in copy.get_toc()[:-1]] == ["A.", "B.", "C.", "D.", "E."]
        assert copy.get_toc()[-1][1] == "References"
        links = 0
        for i, page in enumerate(copy):
            srcpage = doc[first + i]
            assert page.get_label() == str(first + i + 1)
            assert page.get_text() == srcpage.get_text()
            assert page.get_pixmap(dpi=110).samples == srcpage.get_pixmap(dpi=110).samples
            old = srcpage.get_links()
            new = page.get_links()
            assert len(old) == len(new)
            for before, after in zip(old, new):
                assert max(abs(a-b) for a, b in zip(before["from"], after["from"])) < 0.01
                if "uri" in before:
                    assert after["uri"] == before["uri"]
                elif before["page"] < first:
                    assert after["uri"] == prefix + str(before["page"]+1)
                else:
                    assert after["page"] == before["page"] - first
                    assert 0 <= after["page"] < len(copy)
                links += 1
        report.update(first_page=first+1, last_page=len(doc), links=links,
                      identical_rendering_dpi=110)
    return report


def manuscript_test(proof, path, total, check, draft=False):
    src = proof / "source"
    body = (src / "Letter.tex").read_text(encoding="utf8")
    app = (src / "Appendices.tex").read_text(encoding="utf8")
    assert body.index(r"\end{acknowledgments}") < body.index(r"\appendix") < body.index(
        r"\input{Appendices.tex}") < body.index(r"\begin{thebibliography}")
    assert body.count(r"\input{Appendices.tex}") == 1
    sections = re.findall(r"\\section\{[^}]+\}\\label\{app:([^}]+)\}", app)
    assert sections == ["geometry", "sample", "selection", "recovery", "rv"]
    assert not re.search(r"\\begin\{(?:figure|table|deluxetable)\*?\}", app)
    for name in sections:
        assert r"\ref{app:" + name + "}" in body
    for eq in ("field", "mixture", "power", "schur", "floor"):
        assert app.count(r"\label{eq:" + eq + "}") == 1
    for token in ("0.72", "1.37", "26.17", "47.32", "10,892 of 21,774",
                  "53,252 of 56,228", "2,936 of 56,166", "5,646", "762",
                  "18.21", "20.33", "6.55", "393.32", "332.82"):
        assert token in app, token
    tex = body.replace(r"\input{Appendices.tex}", app)
    tmp = proof / "output/Letter_TeX.zip"
    counts = json_data(proof / "checks/word_counts.json")
    assert counts["source_sha256"] == digest(src / "Letter.tex")
    assert counts["appendix_sha256"] == digest(src / "Appendices.tex")
    assert counts["appendix_sections"] == 5 and counts["appendix_text"] > 0
    abstract = body.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0]
    exported = (proof / "output/Abstract.txt").read_text(encoding="utf-8").strip()
    assert readable(abstract) == exported
    assert counts["abstract_plain_whitespace"] == len(exported.split())
    check_abstract_length(counts, draft)
    assert counts["body_inclusive_plus_title"] <= 3500
    assert counts["figures"] == 4 and counts["tables"] == 1
    assert make_table(path) in tex
    assert r"\label{eq:cosine}" in tex and r"\label{eq:scale}" in tex
    assert r"\label{eq:rotate}" in tex and tex.index("{sec:data}") < tex.index(
        r"\begin{figure*}"
    )
    assert r"\label{tab:sample}" in tex
    assert not re.search(r"\\(?:sub)?section\*?\{[^}]*\?", tex)
    for k in (
        "3.81",
        "Anonymous author",
        "The authors must verify",
        "SkyDex",
        "[[",
        "unanimity",
        "Huber",
    ):
        assert k not in tex, k
    for k in (
        "weighted cosine",
        "Along-scan Offsets and One-year Orbits in Gaia DR4",
        r"\label{sec:mitigate}",
        "Practical mitigation of along-scan offsets in epoch astrometry",
        "Fit the offset jointly.", "Propagate calibration uncertainty.",
        "Measure signal loss.", "Test the search.",
        "26 central orbits", "three of five", "4,096", "32 of 66",
        "4,934", "9,915", r"50.0\%", r"94.7\%", r"5.2\%",
        r"\Sigma'=\Sigma+ZVZ^{\mathsf T}",
        "0.759",
        r"57.7\%",
        "$-88.3$",
        "$-1.51$",
        r"32.5\%",
        "0.908",
        "+0.41",
        "26 of 28",
        r"Circles mark 31 orbits with $310\le P<410$~days",
        r"Squares mark six with $210\le P<310$~days and two with $410\le P<510$~days",
        r"27 of 31 orbits with $310\le P<410$~days have the predicted sense",
        "three of eight at 210--310 or 410--510 days",
        "25 of 31 central orbits and two of eight in the flanking intervals",
        "0.562",
        r"0.03\%",
        "0.724",
        r"93.3\%",
        "29 of 31", "49 central orbits", "below 0.002", "nine of the 18",
        "3.23 to 0.02 percentage points",
        "1,084",
        "105 with fewer",
        "385.2-day",
        "HD~33564",
        "20.63",
        "157,331",
        "157,346",
        r"38\%",
        "0.736",
        "151,040",
        "228 of 295",
        "282 of 295",
        r"13.4\%",
        "12, 13, 14, and 14",
        r"14.6\%",
        r"14.8\%",
        r"11.6\%",
        r"10.7\%",
        "0.19, 0.25, and 0.25",
        "0.75",
        r"\label{eq:loss}",
        "used\\_by\\_agis\\_al",
        "MissingNSSBright",
        f"{total['orbit']['n']:,}",
        f"{total['field']['n']:,}",
        f"{total['geometry']['annual'][1]*100:.3f}" + r"\%",
    ):
        assert k in tex, k
    s = {(v["run"], v["band"], v["sample"]): v for v in read(path / "sensitivity.tsv")}
    for r in ("main", "supp"):
        t = s[r, "6+", "year"]
        assert f"{t['positive']} of {t['n']}" in tex
    t = s["main", "6+", "year"]
    assert f"{float(t['percent']):.2f}" + r"\%" in tex
    assert [round(check[name][1] * 1.0e6, 1) for name in ("circle", "twice")] == [164.7, 7.2]
    refs = set(re.findall(r"\\bibitem\[[^]]*\]\{([^}]+)\}", tex))
    used = {
        k
        for match in re.findall(r"\\cite\w*(?:\[[^]]*\])*\{([^}]+)\}", tex)
        for k in match.split(",")
    }
    assert used == refs, (used - refs, refs - used)
    files = {"Letter.tex", "Appendices.tex", "authors.tex", "aastex702.cls"}
    for name, letters in (
        ("geometry", "abcd"),
        ("sample", "abcd"),
        ("recovery", "ab"),
        ("joint", "abcdef"),
    ):
        file = f"figures/{name}.pdf"
        files.add(file)
        with fitz.open(src / file) as fig:
            assert len(fig) == 1
            spans = [
                s
                for b in fig[0].get_text("dict")["blocks"]
                if "lines" in b
                for line in b["lines"]
                for s in line["spans"]
            ]
            tags = {f"({ch})" for ch in letters}
            found = [s for s in spans if s["text"].strip() in tags]
            assert {s["text"].strip() for s in found} == tags and len(found) == len(tags), (
                file,
                found,
            )
            assert all(s["color"] == 0 for s in found)
            assert len(fig[0].get_images()) == 0
    with zipfile.ZipFile(tmp) as z:
        assert z.testzip() is None
        assert set(z.namelist()) == files
        for name in files:
            assert z.read(name) == (src / name).read_bytes()
    log = proof / "checks/letter_pass3.log"
    if log.is_file():
        assert not re.search(
            r"undefined (references|citations)|multiply defined|missing character|"
            r"duplicate ignored|Overfull \\[hv]box|LaTeX Warning|Package .* Warning",
            log.read_text(errors="replace"),
            re.I,
        )
    pdf = proof / "output/pdf/Letter.pdf"
    result = {
        "Letter.pdf": pdf_test(pdf),
        "Appendices.pdf": check_extract(pdf, proof / "output/pdf/Appendices.pdf"),
        "Supporting_data.zip": check_support(proof),
        "appendix_sections": sections,
        "appendix_text": counts["appendix_text"],
        "reader_links": guide_links(pdf, tex),
        "TeX_sha256": digest(tmp),
        "cited_references": len(refs),
        "black_panel_labels": 16,
        "abstract_words": counts["abstract_plain_whitespace"],
        "abstract_within_250_words": max(counts["abstract_plain_whitespace"],
                                          counts["abstract_texcount"]) <= 250,
        "body_text": counts["body_texcount_text"],
        "inclusive": counts["body_inclusive_plus_title"],
    }
    return result


def main():
    draft = draft_mode()
    stars = roster_test()
    used, ledger, packets, dense = coverage_test(stars)
    totals, checks = descriptive_test(used)
    alternate = json_data(ROOT / "checks/perspective.json")
    assert alternate["n"] == len(used)
    assert alternate["orbits"] == totals["orbit"]["n"]
    assert alternate["comparison"] == totals["field"]["n"]
    assert (
        alternate["different_parallaxes"] == 2388
        and alternate["max_orbit_cosine_change"] < 1e-6
    )
    assert alternate["changed_orbit_signs"] == 0 and alternate["max_median_change_uas"] < 1e-8
    for item in read(OUT / "fields_by_G.tsv"):
        near(alternate["field_medians_original_uas"][item["band"]], item["median"], 1e-7)
    raw_record = ROOT / "checks/replay.json"
    if raw_record.is_file():
        replay = json_data(raw_record)
        assert replay["sources"] == len(stars) and replay["retained"] == len(used)
        assert (
            replay["visits"] == checks["visits"]
            and replay["accepted_CCDs"] == ledger["accepted"]
        )
    report = {
        "selection": "recomputed from parent tables and checked against row-level files",
        "drawn": len(stars),
        "kept": len(used),
        "raw_packets": packets,
        "stored_perspective_test_sha256": digest(ROOT / "checks/perspective.json"),
        "stars_by_status": ledger["status"],
        "checksums": {
            "coverage": digest(OUT / "coverage.tsv"),
            "visits": digest(DATA / "visits.tsv.gz"),
            "roster": digest(OUT / "roster.tsv"),
            "plan": digest(HOME / "Design.md"),
        },
        "calibrators": totals["field"]["n"],
        "orbits": totals["orbit"]["n"],
        "visits": checks["visits"],
        "max_power_identity_error": totals["max_identity_error"],
        "max_secondary_cosine_error": checks["C_error"],
        "max_direct_subtraction_error": checks["scale_error"],
        "published_fit_checks": dense,
        "bright_absolute_change_percent": model_check(),
        "case_studies": case_test(),
        "extension": extension_checks(),
        "conditional_sign_control": sign_check(),
        "manuscript": manuscript_test(ROOT, OUT, totals, checks, draft),
        "versions": {
            "python": sys.version.split()[0],
            **{
                k: version(k)
                for k in ("numpy", "scipy", "matplotlib", "PyMuPDF", "pyerfa")
            },
        },
    }
    dump(ROOT / "checks/verification.json", report)
    print(
        "Verification passed",
        report["calibrators"],
        "comparison stars",
        report["orbits"],
        "orbits",
    )


if __name__ == "__main__":
    main()
