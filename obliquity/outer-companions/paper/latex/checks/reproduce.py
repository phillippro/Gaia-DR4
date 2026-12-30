#!/usr/bin/env python3
"""Reproduce count limits and orbital-rank checks from the distributed tables.

Python 3.9+, NumPy and SciPy. No network or raw astrometry is used. See README.
"""
import csv
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.stats import beta, binom, fisher_exact, rankdata

DATA = Path(__file__).resolve().parents[1] / "results"


def read(filename):
    with (DATA / filename).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def lower_tail(efficiencies, k, f):
    """Sum terms 0 through k of the probability generating function."""
    terms = np.zeros(k + 1)
    terms[0] = 1
    for p in np.asarray(efficiencies) * f:
        old = terms.copy()
        terms *= 1 - p
        terms[1:] += p * old[:-1]
    return float(terms.sum())


def limit(efficiencies, k, alpha=0.05):
    if lower_tail(efficiencies, k, 1) >= alpha:
        return 1.0
    return brentq(lambda f: lower_tail(efficiencies, k, f) - alpha, 0.0, 1.0)


def load_inputs():
    rows = read("host_crossmatch.csv")
    hosts = {r["GaiaDR4"]: r for r in rows}
    check(len(hosts) == len(rows) == 262, "Wrong number of unique hosts")
    trials = defaultdict(dict)
    for r in read("recovery_counts.csv"):
        source, sector = r["source_id"], int(r["sector"])
        key = (r["family"], sector)
        check(key not in trials[source], "Duplicate injection cell")
        vals = tuple(int(r[key]) for key in ("n_1_3", "k_1_3", "n_3_10", "k_3_10"))
        check(all(0 <= k <= n for n, k in zip(vals[::2], vals[1::2])), "Invalid count")
        trials[source][key] = np.array(vals)
    check(trials.keys() == hosts.keys(), "Different host sets")
    for source, r in hosts.items():
        high = abs(float(r["Lambda"])) > 30
        check(high == bool(int(r["High"])), "Wrong group")
        check(len(trials[source]) == 12 + 2 * high, "Incomplete angular grid")
        nl, kl, nh, kh = sum(trials[source]["mutual", j] for j in range(12))
        check(nl + nh == 2048, "Inconsistent reference sample size")
        r["counts"] = {"Eff": (nl + nh, kl + kh), "EffLo": (nl, kl), "EffHi": (nh, kh)}
        for key, (n, k) in r["counts"].items():
            check(abs(k / n - float(r[key])) < 1e-12, "Mismatch with Table 3")
    return rows, trials


def count(rows, field="Motion"):
    return sum(int(r[field]) for r in rows)


def reference(rows):
    """Common-incidence upper bound and separate finite-injection allowance."""
    k = count(rows)
    out = {"stars": len(rows), "flags": k}
    for field, label in [("Eff", "1-10"), ("EffLo", "1-3"), ("EffHi", "3-10")]:
        n, hits = np.array([r["counts"][field] for r in rows]).T
        eff = hits / n
        # One-sided exact lower limits with simultaneous failure probability <= 0.01.
        conservative = np.zeros(len(rows))
        pos = hits > 0
        conservative[pos] = beta.ppf(0.01 / len(rows), hits[pos], n[pos] - hits[pos] + 1)
        out[label] = {"E1": float(eff.sum()), "f95": limit(eff, k),
                      "f95_MC": limit(conservative, k, 0.04)}
    return out


def count_ceiling(n, k):
    """Upper bound on mean count using the binomial comparison in Appendix B."""
    if k >= n - 1:
        return n
    return max(k + 1, n * brentq(lambda p: binom.cdf(k, n, p) - 0.04, 0, 1))


def flexible(rows, trials, width):
    """Upper confidence bound on mean occurrence, with variable host probabilities."""
    eff, sizes = [], []
    for r in rows:
        grid = trials[r["GaiaDR4"]]
        if width is None:
            cells = [r["counts"]["EffHi"]]
        else:
            step = width // 15
            cells = [sum(grid["mutual", j][2:] for j in range(i, i + step))
                     for i in range(0, 12, step)]
            cells += [grid[name, 0][2:] for name in ("disk", "inclined")]
        sizes.append(min(n for n, _ in cells))
        eff.append(min(k / n for n, k in cells))
    n = len(rows)
    margin = math.sqrt(0.5 * math.log(100) * sum(1 / m for m in sizes))
    budget = count_ceiling(n, count(rows)) + margin
    out = {"sum_min_eff": sum(eff), "margin": margin}
    # The final unknown is the baseline probability r. Each host has r <= f_i <= Gamma*r.
    for gamma in (1, 2):
        lhs = np.vstack([np.r_[eff, 0],
                         np.column_stack([np.eye(n), -gamma * np.ones(n)]),
                         np.column_stack([-np.eye(n), np.ones(n)])])
        fit = linprog(np.r_[-np.ones(n) / n, 0], A_ub=lhs,
                      b_ub=np.r_[budget, np.zeros(2 * n)], bounds=(0, 1), method="highs")
        check(fit.success, fit.message)
        out["Gamma_" + str(gamma)] = min(1.0, -float(fit.fun))
    return out


def grid_limit(high):
    """Free common weights across mass and period cells, unchanged within each cell."""
    full = [r for r in high if 5 * float(r["Pin"]) <= 365.25 * math.sqrt(2)]
    ids = {r["GaiaDR4"] for r in full}
    cells = defaultdict(dict)
    for row in read("mass_period_counts.csv"):
        cell = tuple(float(row[key]) for key in ("mlo", "mhi", "plo", "phi"))
        source = row["source_id"]
        check(source not in cells[cell], "Repeated star within cell")
        cells[cell][source] = (int(row["n"]), int(row["any"]))
    check(len(cells) == 12 and len(full) == 71, "Incomplete mass-period grid")
    lower = []
    for cell in cells.values():
        check(set(cell) == ids, "Incorrect full-window host set")
        n, hits = np.array(list(cell.values())).T
        check(np.all((n > 0) & (hits >= 0) & (hits <= n)), "Invalid grid counts")
        lower.append(sum(hits / n) - math.sqrt(0.5 * math.log(len(cells) / 0.01) * sum(1 / n)))
    return {"hosts": len(full), "lower_E1": min(lower),
            "f95": min(1, count_ceiling(len(full), count(full)) / min(lower))}


def selection_checks(high):
    eff = np.array([float(r["EffHi"]) for r in high])
    flags = count(high)
    omit = [limit(np.delete(eff, i), flags - int(r["Motion"])) for i, r in enumerate(high)]
    retained = [r for r in high if r["Missing"] == "0"]
    # This cut depends on the astrometric outcome. The naive number is NOT a valid
    # confidence bound for the original group or a recalibrated selection model.
    naive = limit([float(r["EffHi"]) for r in retained], count(retained))
    return {"single_deletions": [min(omit), max(omit)],
            "P_K_le_observed_if_f_half": lower_tail(eff, flags, 0.5),
            "after_parallax_filter": {"retained": len(retained), "flags": count(retained),
                                      "invalid_naive_limit": naive},
            "median_efficiency": {c: float(np.median([float(r["EffHi"]) for r in high
                                                       if r["Class"] == c]))
                                  for c in ("small", "hot")}}


def controls(high):
    """Replace each target response by its mean across quiet matched controls."""
    table = read("control_efficiencies.csv")
    ids = {r["GaiaDR4"] for r in high}
    answer = {}
    for kind in ("field", "transit"):
        group = [r for r in table if r["type"] == kind]
        check(len(group) == len(ids) and {r["source_id"] for r in group} == ids,
              "Wrong target set in control comparison")
        check(all(int(r["controls"]) or float(r["efficiency"]) == 0 for r in group),
              "Unmatched target has positive sensitivity")
        answer[kind] = {"matched": sum(int(r["controls"]) > 0 for r in group),
                        "f95": limit([float(r["efficiency"]) for r in group], count(high))}
    return answer


def inventory(rows):
    """Reconstruct the six cuts of Table 1 using planets and distinct hosts."""
    ids = {r["GaiaDR4"]: r for r in rows}
    excluded = {r["source_id"] for r in read("exclusions.csv")}
    check(len(excluded) == 41 and len(excluded | set(ids)) == 303, "Invalid parent list")
    exterior = read("exterior_planets.csv")
    check(len({(r["source_id"], r["outer"]) for r in exterior}) == len(exterior),
          "Duplicate planets")
    result = {}
    by_host = defaultdict(list)
    for r in exterior:
        ref = ids[r["source_id"]]
        check(ref["Planet"] == r["inner"] and ref["High"] == r["high"],
              "Invalid reference planet or class")
        ratio, years = float(r["P_ratio"]), float(r["P_yr"])
        check(ratio > 1 and int(r["P_limit"]) == 0, "Invalid exterior period")
        in_window = ratio >= 5 and math.sqrt(2) <= years <= 4*math.sqrt(2)
        giant = (in_window and r["mass_limit"] == "0" and
                 1 <= float(r["mass_mj"] or 0) <= 10)
        r["cuts"] = (True, ratio >= 2, ratio >= 5, ratio >= 5 and years >= 1, in_window, giant)
        by_host[r["source_id"]].append(r)
    for source, r in ids.items():
        for field, j in [("Nout", 0), ("N5", 2), ("NW", 4)]:
            check(int(r[field]) == sum(p["cuts"][j] for p in by_host[source]),
                  "Catalogue mismatch with Table 3")
    for label, val in (("high", "1"), ("lower", "0")):
        result[label] = {}
        for j, key in enumerate(["exterior", "twice", "five", "year", "window", "giant"]):
            chosen = [r for r in exterior if r["high"] == val and r["cuts"][j]]
            result[label][key] = [len(chosen), len({r["source_id"] for r in chosen})]
    return result


def cone_bound(pair):
    """Infimum in degrees for a fixed outer pole and stationary initial spin."""
    i, o = (math.radians(min(float(pair[k]), 180-float(pair[k]))) for k in ("in_i", "out_i"))
    angle = abs(math.radians(float(pair["lambda_deg"])))
    lo, hi = abs(i-o), math.pi / 2
    for _ in range(64):
        t = (lo+hi)/2
        c = (math.cos(t) - math.cos(i)*math.cos(o)) / (math.sin(i)*math.sin(o))
        d = math.acos(min(1, max(-1, c)))
        v = min(math.pi/2, max(0, angle-d))
        if math.asin(math.sin(o)*math.sin(v)) > t:
            lo = t
        else:
            hi = t
    return math.degrees(hi)


def geometry(rows):
    pairs = [r for r in read("joint_orbits.csv") if float(r["outer_mass_mj"]) < 13]
    pairs.sort(key=lambda r: abs(float(r["lambda_deg"])))
    n = len(pairs)
    check(n == 9 and len({p["source_id"] for p in pairs}) == n, "Wrong joint sample")
    check(len({abs(float(p["lambda_deg"])) for p in pairs}) == n, "Tied projected angles")
    survey = {r["GaiaDR4"]: r for r in rows}
    overlap = [p for p in pairs if p["source_id"] in survey]
    check(len(overlap) == 7, "Incorrect orbit sample overlap")
    for p in overlap:
        r = survey[p["source_id"]]
        check(float(r["Lambda"]) == float(p["lambda_deg"]) and
              float(r["JMin"]) == float(p["tilt_min"]), "Different angle inputs")
    tilts = [float(p["tilt_min"]) for p in pairs]
    check(len(set(tilts)) == n, "Tied median minimum tilts")
    # Odd n, untied ranks. Use integers for the two-sided permutation threshold.
    ranks = tuple(range(-(n // 2), n // 2 + 1))
    norm = sum(i*i for i in ranks)
    def score(order):
        return sum(a*b for a, b in zip(ranks, order))
    actual = score(rankdata(tilts).astype(int) - (n + 1) // 2)
    extreme = sum(abs(score(v)) >= abs(actual) for v in itertools.permutations(ranks))
    angles = np.array([[float(p[k]) for p in pairs] for k in ("in_i", "out_i")])
    i, o = np.minimum(angles, 180 - angles)
    lo, hi = max(abs(i-o)), min(90, min(i+o))
    check(lo < hi, "No shared interval")
    # The common interval permits both rank extremes. Solve for the relative
    # node on one inclination branch and verify the angle by forward projection.
    i, o = np.radians(i), np.radians(o)
    a, b = np.cos(i)*np.cos(o), np.sin(i)*np.sin(o)
    targets = np.linspace(lo, hi, n+2)[1:-1]
    for goal in [targets, targets[::-1]]:
        cos_node = (np.cos(np.radians(goal)) - a) / b
        check(np.all(np.abs(cos_node) <= 1), "No real node")
        predicted = np.degrees(np.arccos(abs(a + b * np.cos(np.arccos(cos_node)))))
        check(np.allclose(predicted, goal, rtol=0, atol=1e-9), "Projection failure")
    return {"pairs": n, "overlap": len(overlap), "rho_minimum": float(actual / norm),
            "permutations": math.factorial(n), "two_sided_p": int(extreme) / math.factorial(n),
            "common_interval_deg": [float(lo), float(hi)],
            "stationary_cone_deg": {r["inner"]: cone_bound(r) for r in pairs}}


def main():
    rows, trials = load_inputs()
    high, low = [[r for r in rows if r["High"] == label] for label in ("1", "0")]
    def group_info(group):
        return {"stars": len(group), "visits": count(group, "Nvis"),
                "N5_planets": count(group, "N5"),
                "N5_hosts": sum(int(r["N5"]) > 0 for r in group),
                "motion": count(group), "window": count(group, "Window"),
                "motion_missing_parallax": count([r for r in group if r["Missing"] == "1"])}
    comparison = [[count(g), len(g) - count(g)] for g in (high, low)]
    samples = {name+suffix: [r for r in g if cls is None or r["Class"] == cls]
               for name, g in (("high", high), ("lower", low))
               for cls, suffix in [(None, ""), ("small", "_small"), ("hot", "_hot")]}
    answer = {"survey": [group_info(g) for g in (high, low)],
              "catalogue": inventory(rows), "controls": controls(high),
              "fisher_motion_p": float(fisher_exact(comparison)[1]),
              "limits": {name: reference(g) for name, g in samples.items()},
              "sensitivity": selection_checks(high), "geometry": geometry(rows),
              "flexible": {str(w or "isotropic"): flexible(high, trials, w)
                           for w in (None, 30, 15)},
              "hot_giant_30": flexible(samples["high_hot"], trials, 30),
              "mass_period": grid_limit(high)}
    print(json.dumps(answer, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
