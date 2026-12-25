"""Verify every published pair orbit and reconstruct the fits from observations.

The numerical check solves Kepler's equation by bisection, independent of the
Newton iteration in the search. A supporting plane of the negative squared
residual objective bounds improvements at each reported period and phase.
"""
import json
from collections import defaultdict

import numpy as np

import joint_shapes
import relative
import resolved
from eccentric import SHAPES
from epochs import blocks
from explorer import keyed, read
from long_sensitivity import WINDOWS
from search import reflex, score
from survey import N_NULL, NOISE
from verify_attribution import Attributions
from verify_size import Forecasts, Sizes


def require(test, message):
    if not test:
        raise ValueError(message)


def values(rows, k):
    return np.array([float(r[k]) for r in rows])


def run_checks(scan, span, rows):
    """Recompute every reported shape at its own winning grid point."""
    p = values(rows, "grid_day")
    exact = np.empty(len(p))
    for i, w in enumerate(WINDOWS):
        lo, hi, k = ((1.0, 300.0, 5), (300.0, min(span / 2, 900.0), 20), (300.0, span, 40))[i]
        n = int(np.ceil(k * span * (1 / lo - 1 / hi))) + 1
        freqs = np.linspace(1 / hi, 1 / lo, n)
        chosen = [j for j, r in enumerate(rows) if r["window"] == w]
        require(
            len(chosen) == len(SHAPES) and all(int(rows[j]["grid_size"]) == n for j in chosen),
            "Inconsistent reported grid",
        )
        idx = np.rint((1 / p[chosen] - freqs[0]) / (freqs[1] - freqs[0])).astype(int)
        require((idx >= 0).all() and (idx < n).all(), "Index outside frequency grid")
        exact[chosen] = 1 / freqs[idx]
    np.testing.assert_allclose(exact, p, rtol=6.0e-10)
    e = values(rows, "ecc")
    ph = values(rows, "phase")
    m = 2 * np.pi * np.remainder(scan.t[:, None] / exact + ph, 1.0)
    lo, hi = m - e, m + e
    for _ in range(56):
        z = (lo + hi) * 0.5
        left = z - e * np.sin(z) < m
        lo = np.where(left, z, lo)
        hi = np.where(left, hi, z)
    require(np.max(np.abs(z - e * np.sin(z) - m)) < 5.0e-14, "Bisection failed")
    c, s = np.cos(z) - e, np.sqrt(1 - e * e) * np.sin(z)
    u, v = (scan.data[["u", "v"]].to_numpy() / scan.sigma[:, None]).T[:, :, None]
    bank = np.stack((u * c, u * s, v * c, v * s), axis=2)
    bank = scan.resid(bank.reshape(len(scan.t), -1)).reshape(bank.shape)
    coef = np.array([values(rows, k) for k in "AFBG"]).T
    resid = scan.z[:, None] - np.einsum("ijk,jk->ij", bank, coef)
    gain = scan.chi - np.sum(resid ** 2, axis=0)
    np.testing.assert_allclose(gain, values(rows, "gain"), rtol=2.0e-8, atol=2.0e-8)
    np.testing.assert_allclose(
        score(gain / scan.chi, scan.df0), values(rows, "score"), rtol=2.0e-8, atol=2.0e-8
    )
    gradient = np.einsum("ijk,ij->jk", bank, resid)
    support = np.linalg.svd(gradient.reshape(-1, 2, 2), compute_uv=False).sum(axis=1)
    # An upper bound at fixed period. Allow rounding of printed coefficients.
    gap = 2 * (support * values(rows, "limit_mas") - np.sum(gradient * coef, axis=1))
    require(
        np.max(np.abs(gap) / (1 + gain)) < 1.0e-5,
        "Reported solution is not stationary at fixed shape",
    )
    return float(np.max(np.abs(gap) / (1 + gain)))


def grouped(rows, keys):
    data = defaultdict(list)
    for r in rows:
        data[tuple(r[k] for k in keys)].append(r)
    return data


def check_shapes(out, stem, summary, expected):
    tag = stem + "_shapes"
    raw = read(out, stem + "_shape_grid")
    grid = grouped(raw, ("source_id", "window"))
    circ = {
        (r["source_id"], r["window"]): r
        for r in read(out, "relative" if stem == "relative" else "expanded_joint")
    }
    picked = {(r["source_id"], r["window"]): r for r in read(out, tag)}
    require(
        set(grid) == set(circ) == set(picked) == {(sid, w) for sid in expected for w in WINDOWS},
        "Pair search coverage",
    )
    require(
        summary["templates"] == len(SHAPES)
        and int(values(raw, "grid_size").sum()) == summary["total_grid_points"],
        "Pair grid size",
    )
    for key, items in grid.items():
        require(
            [(float(r["ecc"]), float(r["phase"])) for r in items] == SHAPES, "Missing pair shape"
        )
        original = circ[key]
        for field in (
            "source_id",
            "companion_id",
            "name",
            "formal_pair",
            "grid_day",
            "axis_mas",
            "dark_mj",
            "score",
            "at_cap",
            "matched",
            "visits",
            "reference_visits",
            "groups",
        ):
            require(items[0][field] == original[field], "Changed circular control " + field)
        best = picked[key]
        require(
            float(best["score"]) == max(values(items, "score"))
            and any(all(best[k] == v for k, v in item.items()) for item in items),
            "Wrong pair maximum",
        )
        for law in NOISE:
            require(
                float(items[0][law + "_fixed_shape"]) == float(original[law + "_source"])
                and float(best[law + "_fixed_shape"]) <= float(best[law + "_source"]),
                "Pair shape trial adjustment",
            )
    a = values(raw, "axis_mas")
    limit = values(raw, "limit_mas")
    h = values(raw, "host_mj")
    par = values(raw, "parallax_mas")
    p = values(raw, "grid_day")
    coef = np.array([values(raw, k) for k in "AFBG"]).T.reshape(-1, 2, 2)
    np.testing.assert_allclose(
        np.linalg.svd(coef, compute_uv=False)[:, 0], a, rtol=1.0e-7, atol=1.0e-9
    )
    np.testing.assert_allclose(reflex(p, np.minimum(13, 0.3 * h), h, par), limit, rtol=1.0e-7)
    np.testing.assert_allclose(
        reflex(p, values(raw, "dark_mj"), h, par), a, rtol=1.0e-7, atol=1.0e-9
    )
    require(np.all(a <= limit + 1.0e-7), "Pair motion exceeds physical bound")
    for k in NOISE:
        faps = values(raw, k + "_fixed_shape")
        require(np.min(faps) >= 0.0001 and np.max(faps) <= 1, "Invalid fixed-shape tails")
        np.testing.assert_allclose(faps * 10000, np.round(faps * 10000), atol=1.0e-8, rtol=0)
    return grouped(raw, ("source_id",))


def check_relative_series(out, inputs):
    rows = read(out, "relative_visits")
    used = {sid for sid, r in inputs.items() if r["diff_status"] == "test"}
    series = grouped(rows, ("source_id",))
    require(len(rows) == 5638 and {k[0] for k in series} == used, "Relative visit count")
    peaks = keyed(out, "relative_shapes", winner="True")
    for (sid,), v in series.items():
        item = inputs[sid]
        require(
            len(v) == int(item["matched"])
            and all(r["companion_id"] == item["companion_id"] for r in v),
            "Relative reference identity",
        )
        for k in ["transit_id", "reference_transit_id"]:
            require(len({r[k] for r in v if r[k].isdigit()}) == len(v), "Nonunique paired visit")
        days = values(v, "tcb_days_j2010")
        require(
            np.all(np.diff(days) >= 0) and np.ptp(days) >= 900 and len(v) >= 20,
            "Insufficient matched span",
        )
        require(
            np.max(np.abs(days - values(v, "reference_days_j2010"))) * 86400 < 60,
            "Time difference between visits",
        )
        g = blocks(days)
        np.testing.assert_array_equal(g, values(v, "group7"))
        require(g[-1] + 1 == int(item["groups"]) >= 12, "Relative time blocks")
        require(
            (values(v, "sigma_mas") > 0).all() and (values(v, "leverage") < 1).all(),
            "Visit weights",
        )
        np.testing.assert_allclose(
            np.sum((values(v, "null_residual_mas") / values(v, "sigma_mas")) ** 2),
            float(item["chi2"]),
            rtol=1.0e-8,
        )
        np.testing.assert_allclose(
            len(v) - np.sum(values(v, "leverage")), float(item["diff_dof"]), atol=1.0e-8
        )
        peak = peaks[sid]
        r0 = values(v, "null_residual_mas")
        residual = values(v, "residual_mas")
        np.testing.assert_allclose(r0 - values(v, "projected_orbit_mas"), residual, atol=1.0e-10)
        np.testing.assert_allclose(
            (r0 ** 2 - residual ** 2) / values(v, "sigma_mas") ** 2, values(v, "gain"), atol=1.0e-9
        )
        np.testing.assert_allclose(values(v, "gain").sum(), float(peak["gain"]), rtol=1.0e-8)
        require(
            (values(v, "phase") >= 0).all() and (values(v, "phase") <= 1.0).all(), "Relative phase"
        )
    return series


def observations(raw, out, grids, series, inputs, ownership, sizes, forecasts):
    jobs = joint_shapes.jobs_for(raw, out, N_NULL)
    worst = 0.0
    for _, meta, frames, options, _ in jobs:
        sid = meta["source_id"]
        s, _ = resolved.stack(frames, options, sid)
        items = grids["joint"][
            sid,
        ]
        span = np.ptp(frames[sid].day.to_numpy())
        worst = max(worst, run_checks(s, span, items))
    for job in relative.distinct(jobs):
        info, triple = relative.prepare(job)
        sid = info["source_id"]
        require(
            inputs[sid]["diff_status"] == info["diff_status"]
            and int(inputs[sid]["directions"]) == info["directions"],
            "Relative choice of direction",
        )
        if triple is None:
            continue
        s, a, b = triple
        ownership.raw(job, s, a, b)
        sizes.raw(sid, s)
        forecasts.raw(job, s, a, b)
        rows = series[
            sid,
        ]
        require(
            a.transit_id.tolist() == [r["transit_id"] for r in rows]
            and b.transit_id.tolist() == [r["reference_transit_id"] for r in rows],
            "Wrong transit IDs",
        )
        for key, original in (
            ("raw_difference_mas", a.y - b.y),
            ("correction_mas", s.data.y - (a.y - b.y)),
            ("tcb_days_j2010", a.day),
            ("reference_days_j2010", b.day),
            ("scan_e", a.u),
            ("scan_n", a.v),
            ("leverage", s.h),
            ("sigma_mas", s.sigma),
            ("null_residual_mas", s.z * s.sigma),
        ):
            np.testing.assert_allclose(values(rows, key), original, rtol=1.0e-11, atol=1.0e-10)
        worst = max(worst, run_checks(s, np.ptp(s.t), grids["relative"][sid,]))
    return worst


def check_followup(out, eligible):
    from followup import B16, WIDE

    joint = keyed(out, "joint_shapes", winner="True")
    pair = keyed(out, "relative_shapes", winner="True")
    views = read(out, "pair_transfer")
    transfers = grouped(views, ("source_id", "origin"))
    require(
        set(transfers) == {(sid, method) for sid in eligible for method in ("joint", "relative")},
        "Incomplete transfer",
    )
    for (sid, method), items in transfers.items():
        expected = {"target", "reference", "difference"}
        if sid in (B16, WIDE):
            expected.update(["AF1-4", "AF6-9"])
        require(
            len(items) == len(expected) and {r["view"] for r in items} == expected, "Transfer views"
        )
        peak = pair[sid] if method == "relative" else joint[sid]
        for r in items:
            require(
                all(
                    r[k] == peak[k]
                    for k in ("source_id", "companion_id", "grid_day", "ecc", "phase")
                ),
                "Unexpected transfer orbit",
            )
            require(
                float(r["response_sigma"]) > 0
                and float(r["free_gain"]) + 1.0e-6 >= float(r["same_gain"]),
                "Transfer refit",
            )
            g = (float(r["scale"]) / float(r["response_sigma"])) ** 2
            np.testing.assert_allclose(
                g * (2.0 * float(r["response"]) - 1.0),
                float(r["same_gain"]),
                rtol=1.0e-7,
                atol=1.0e-6,
            )
            if r["view"] == "difference":
                if method == "joint":
                    np.testing.assert_allclose(
                        float(r["free_score"]),
                        float(peak["joint_diff_score"]),
                        rtol=1.0e-5,
                        atol=1.0e-6,
                    )
                else:
                    np.testing.assert_allclose(
                        float(r["same_gain"]), float(peak["gain"]), rtol=2.0e-6, atol=1.0e-6
                    )
            require((sid == WIDE) == bool(r["span_kms"]), "External velocity link")
    folds = grouped(read(out, "relative_holdout"), ("source_id",))
    require(set(folds) == {(WIDE,), (B16,)}, "Differential holdouts")
    report = {"fixed_transfers": len(views)}
    for (sid,), items in folds.items():
        require([r["fold"] for r in items] == [str(i) for i in range(6)], "Incomplete holdouts")
        total = int(eligible[sid]["matched"])
        require(
            sum(int(r["n_test"]) for r in items) == total
            and all(int(r["n_train"]) + int(r["n_test"]) == total for r in items),
            "Holdout counts",
        )
        require(items[0]["day"] == pair[sid]["grid_day"], "Different full relative fit")
        previous = None
        for r in items[1:]:
            require(
                previous is None or float(r["test_start"]) > previous, "Overlapping test intervals"
            )
            previous = float(r["test_end"])
            require(
                int(r["n_ref_correction"])
                <= int(eligible[sid]["reference_visits"]) - int(r["n_test"]),
                "Reference fit reused held-out visits",
            )
            np.testing.assert_allclose(
                float(r["null_error"]) - float(r["wave_error"]),
                float(r["gain"]),
                rtol=1.0e-7,
                atol=1.0e-6,
            )
            if sid == WIDE:
                np.testing.assert_allclose(
                    float(r["best_rv_delta"]),
                    min(float(r["chi_plus"]), float(r["chi_minus"])) - float(r["chi_constant"]),
                    atol=1.0e-7,
                )
        report[sid] = dict(
            retained=sum(r["near_full"] == "True" for r in items[1:]),
            folds=5,
            improved=sum(float(r["gain"]) > 0 for r in items[1:]),
        )
    return report


def verify_certificates(out, expected):
    from pair_bounds import CEILINGS, MASS

    bounds = read(out, "pair_bounds")
    groups = grouped(bounds, ("fit", "source_id"))
    labels = [str(int(k)) for k in CEILINGS] + ["span"]
    require(
        set(groups) == {(mode, k) for mode, ids in expected.items() for k in ids},
        "Changed sample in pair bounds",
    )
    for (mode, sid), rows in groups.items():
        require([r["range"] for r in rows] == labels, "Incorrect maximum periods")
        require(np.all(np.diff(values(rows, "max_period_d")) > 0), "Pair bound window order")
        for m in list(MASS) + ["q01", "q04"]:
            circ = values(rows, m + "_circular")
            any_e = values(rows, m + "_any")
            require(
                np.all((0 <= circ) & (circ <= any_e + 1.0e-7)) and np.isfinite(any_e).all(),
                "Invalid orbit bound",
            )
        for shape in ("any", "circular"):
            arr = np.array([values(rows, k + "_" + shape) for k in MASS])
            require(np.all(np.diff(arr, axis=0) >= -1.0e-6), "Inconsistent bound at higher mass")
    summary = read(out, "bound_summary")
    report = {}
    expected_n = 0
    for fit, stems in [
        ("single", ("expanded", "expanded_shapes")),
        ("joint", ("expanded_joint", "joint_shapes")),
        ("relative", ("relative", "relative_shapes")),
    ]:
        if fit == "single":
            series = read(out, "evidence_bounds") + read(out, "additional_bounds")
            for r in series:
                r["range"] = (
                    "span" if r["full_baseline"] == "True" else str(int(float(r["max_period_d"])))
                )
        else:
            series = [r for r in bounds if r["fit"] == fit]
        for scope in ("all", "formal"):
            for label, stem in zip(("circular", "any"), stems):
                name = stem + ("_formal" if scope == "formal" else "")
                sample = keyed(out, name, winner="True")
                if name.startswith("relative"):
                    data = json.loads((out / "relative.json").read_text())[name]
                elif name.startswith("joint_shapes"):
                    data = json.loads((out / "joint_shapes.json").read_text())[name]
                elif name == "expanded":
                    data = json.loads((out / "additional.json").read_text())["expanded"]
                else:
                    data = json.loads((out / "expanded_trials.json").read_text())[name]
                threshold = max(data[law + "_union_99"] for law in NOISE)
                subset = [
                    r
                    for r in summary
                    if r["fit"] == fit and r["scope"] == scope and r["shape"] == label
                ]
                for period in labels:
                    sources = [
                        r for r in series if r["range"] == period and r["source_id"] in sample
                    ]
                    require(len(sources) == len(sample), "Small-signal sample size")
                    for m in list(MASS) + ([] if fit == "single" else ["q01", "q04"]):
                        expected_n += 1
                        [entry] = [r for r in subset if r["range"] == period and r["mass"] == m]
                        key = m + "_" + label
                        if fit == "single":
                            prefix = {"Earth": "earth", "Neptune": "neptune", "Jupiter": "one"}[m]
                            kind = (
                                "circular"
                                if label == "circular"
                                else ("folded" if period == "span" and m != "Jupiter" else "any_e")
                            )
                            key = prefix + "_" + kind + "_score_upper"
                        kept = values(sources, key)
                        require(
                            int(entry["n"]) == len(sample)
                            and int(entry["below"]) == int(np.sum(kept < threshold)),
                            "Different small-signal summary",
                        )
                        np.testing.assert_allclose(
                            [float(entry["max_bound"]), float(entry["threshold"])],
                            [max(kept), threshold],
                            rtol=1.0e-9,
                        )
                        if period == "span" and m == "Neptune" and label == "any":
                            report[fit + "_" + scope + "_neptune_below"] = int(entry["below"])
    require(len(summary) == expected_n, "Incomplete certificate summary")
    report.update(bounds=len(bounds), summaries=expected_n)
    return report


def check(out, raw, validate_pool):
    summary = {
        k: json.loads((out / (k + ".json")).read_text()) for k in ["joint_shapes", "relative"]
    }
    base = keyed(out, "expanded_joint", winner="True")
    relative_meta = keyed(out, "relative_inputs")
    pairs = {tuple(sorted((r["source_id"], r["companion_id"]))) for r in base.values()}
    require(
        len(pairs) == len(relative_meta) == 108
        and pairs
        == {tuple(sorted((r["source_id"], r["companion_id"]))) for r in relative_meta.values()},
        "Duplicate or missing relative pair",
    )
    require(
        sum(int(r["directions"]) for r in relative_meta.values()) == 124, "Number of directions"
    )
    eligible = {k: r for k, r in relative_meta.items() if r["diff_status"] == "test"}
    require(
        len(eligible) == 102 and sum(r["formal_pair"] == "True" for r in eligible.values()) == 39,
        "Relative cohort",
    )
    for sid, r in relative_meta.items():
        require(
            all(
                r[k] == base[sid][k]
                for k in ("name", "formal_pair", "companion_id", "diff_status", "matched")
            ),
            "Incorrect reference assignment",
        )
    visit_table = check_relative_series(out, relative_meta)
    report = dict(relative_visits=sum(map(len, visit_table.values())))
    require(
        report["relative_visits"] == summary["relative"]["matched_visits"], "Relative summary count"
    )
    grids = {}
    for root, table in [("joint", base), ("relative", eligible)]:
        stats = summary["joint_shapes" if root == "joint" else "relative"]
        grids[root] = check_shapes(out, root, stats, table)
        report[root + "_grid_points"] = stats["total_grid_points"]
        report[root + "_grid_fits"] = sum(map(len, grids[root].values()))
        stems = [root + "_shapes"] if root == "joint" else [root, root + "_shapes"]
        for stem in stems:
            complete = {}
            for suffix in ["", "_formal"]:
                name = stem + suffix
                expected = {
                    sid for sid, v in table.items() if not suffix or v["formal_pair"] == "True"
                }
                rows = read(out, name)
                n = validate_pool(rows, stats[name], expected)
                groups = {tuple(sorted((r["source_id"], r["companion_id"]))) for r in rows}
                require(len(groups) == stats[name]["pairs"], "Wrong count of pairs")
                for r in rows:
                    key = r["source_id"], r["window"]
                    if suffix:
                        v = complete[key]
                        require(
                            all(
                                v[k] == r[k]
                                for k in (
                                    "source_id",
                                    "grid_day",
                                    "ecc",
                                    "phase",
                                    "score",
                                    "wild_source_union",
                                    "gaussian_source_union",
                                    "winner",
                                )
                            )
                            and all(
                                float(v[k + "_union"]) >= float(r[k + "_union"]) for k in NOISE
                            ),
                            "Changed fit when subsetting pairs",
                        )
                    else:
                        complete[key] = r
                report[name] = dict(tests=len(expected), pairs=len(groups), both_below_1pct=n)
    report["paired_predictions"] = check_followup(out, eligible)
    ownership = Attributions(out, visit_table)
    sizes = Sizes(out)
    forecasts = Forecasts(out)
    report["attribution"] = ownership.stats()
    report["certificates"] = verify_certificates(out, {"joint": base, "relative": eligible})
    if raw is not None:
        report["max_scaled_stationarity_gap"] = observations(
            raw, out, grids, visit_table, relative_meta, ownership, sizes, forecasts
        )
        require(sizes.count == len(eligible), "Incomplete amplitude validation")
        require(forecasts.refits == 5 * len(forecasts.by_fit), "Incomplete forecast validation")
    report["conditional_sizes"] = sizes.stats()
    report["size_predictions"] = forecasts.stats()
    return report
