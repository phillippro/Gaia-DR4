"""Independent checks of projected-mass counts, schedules and design calculations."""
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path
import unittest

from audit import ROOT, rows, zone, band, population
from design import power, central_probability


def result(stem):
    with (ROOT / "results" / (stem + ".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class CensusChecks(unittest.TestCase):
    def test_transitions(self):
        self.assertEqual(
            [zone(v) for v in (0.099, 0.1, 1, 2, 5, 10, 20)],
            ["small", "warm", "transition", "middle", "cold", "wide", "distant"],
        )
        self.assertEqual([population(m) for m in (0.7999, 0.8, 1.0)], ["low", "mid", "high"])
        self.assertEqual(band(2.7 * 0.8, 0.8), "line")

    def test_source_identity(self):
        t = result("targets")
        self.assertEqual(len(t), 546)
        self.assertEqual(
            {s["name"] for s in t}, {r["name"] for r in rows("stars.tsv") if r["dwarf"] == "True"}
        )
        b = [s for s in t if s["match"] == "pass"]
        self.assertEqual(len(b), 493)
        self.assertEqual(len({int(s["dr4_source_id"]) for s in b}), len(b))
        self.assertEqual(sum(s["oo_entry"] == "1" for s in b), 16)
        self.assertEqual(sum(s["in_448"] == "1" for s in b), 3)
        self.assertTrue(
            all(s["in_parent"] == "1" and s["oo_entry"] == "1" for s in b if s["in_448"] == "1")
        )
        self.assertEqual(sum(x["edr3_source_id"] != x["dr4_source_id"] for x in b), 5)
        self.assertTrue(
            all(float(s["pos_arcsec"]) <= 0.1 and float(s["cls_plx_gap_pct"]) <= 10 for s in b)
        )

    def test_legacy_counts(self):
        h = {s["name"]: float(s["mass_c"]) for s in rows("stars.tsv") if s["dwarf"] == "True"}
        cand = [v for v in rows("signals.tsv") if v["hostname"] in h and v["status"] in ("K", "C")]
        w = [
            v for v in cand if 0.3 <= float(v["mass_med"]) < 20 and 0.1 <= float(v["axis_med"]) < 20
        ]
        self.assertEqual((len(w), len({s["hostname"] for s in w})), (84, 61))
        self.assertEqual(sum(h[v["hostname"]] < 0.8 for v in w), 1)
        n = [
            sum(lo <= float(v["axis_med"]) < hi for v in w)
            for lo, hi in ((0.1, 1), (1, 5), (5, 10), (10, 20))
        ]
        self.assertEqual(n, [20, 49, 10, 5])
        for lo, hi, ref in ((0.3, 20, [14, 7, 13]), (5, 20, [1, 2, 1])):
            ratios = [
                float(v["axis_med"]) / (2.7 * h[v["hostname"]])
                for v in cand
                if lo <= float(v["mass_med"]) < hi
            ]
            counts = [
                sum(10 ** z <= r < 10 ** (z + 0.15) for r in ratios)
                for z in (-0.225, -0.075, 0.075)
            ]
            self.assertEqual(counts, ref)
            bands = next(
                s
                for s in result("bands")
                if s["centre"] == "nominal"
                and s["half_width_dex"] == "0.075"
                and float(s["lower"]) == lo
                and int(s["upper"]) == hi
            )
            self.assertEqual([int(bands[label]) for label in ("inside", "central", "outside")], ref)

    def test_legacy_injections(self):
        shown = [
            t
            for t in result("rv_recovery")
            if t["group"] == "all" and float(t["lo"]) == 5 and t["zone"] == "a5_20"
        ]
        self.assertEqual([(int(t["selected"]), int(t["trials"])) for t in shown], [(6898, 12852)])
        old = {(r["name"], r["region"]): (r["trials"], r["hits"]) for r in rows("rv_trials.tsv")}
        new = {
            (r["name"], r["zone"]): (r["trials"], r["hits"])
            for r in rows("full_trials.tsv")
            if r["lo"] == "5"
        }
        self.assertEqual(old, new)
        for r in rows("full_trials.tsv"):
            self.assertTrue(0 <= int(r["hits"]) <= int(r["trials"]))

    def test_review_flags(self):
        sample = result("review")
        self.assertEqual(len(sample), 42)
        self.assertEqual(
            Counter(r["first_flag"] for r in sample),
            Counter(stellar_fit=27, substellar_fit=5, check_neighbour=8, imaged=2),
        )
        self.assertEqual(sum(r["neighbour_flag"] == "1" for r in sample), 21)
        self.assertEqual(sum(r["rv_trend"] == "1" for r in result("targets")), 69)
        self.assertTrue(
            all(
                s["match"] == "pass" and s["rv_trend"] == "1" and float(s["hgca_chisq"]) > 25
                for s in sample
            )
        )
        self.assertEqual(sum(s["group"] == "low" for s in sample), 12)
        self.assertTrue(
            all(
                r["an_stellar"] == "1" or r["neighbour_flag"] == "1"
                for r in sample
                if r["group"] == "low"
            )
        )

    def test_velocities(self):
        stars = {s["name"]: s for s in rows("stars.tsv") if s["dwarf"] == "True"}
        epoch = defaultdict(list)
        with gzip.open(ROOT / "inputs/velocities.tsv.gz", "rt") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                epoch[r["name"]].append(float(r["jd"]))
        self.assertEqual(set(stars), set(epoch))
        self.assertEqual(sum(map(len, epoch.values())), 87771)
        for name, t in epoch.items():
            s = stars[name]
            self.assertEqual(len(t), int(s["visits"]))
            self.assertEqual(t, sorted(t))
            self.assertAlmostEqual((t[-1] - t[0]) / 365.25, float(s["span_yr"]), places=6)

    def test_epochs(self):
        schedule = {v["source_id"]: v for v in rows("schedules.tsv")}
        self.assertEqual(sum(int(v["raw"]) for v in schedule.values()), 50918)
        obs = rows("transits.tsv")
        self.assertEqual(len({(r["source_id"], r["transit_id"]) for r in obs}), len(obs))
        self.assertTrue(
            all(
                math.isfinite(float(r[k]))
                for r in obs
                for k in ("t_ast_yr", "psi", "plx_factor", "ast_obs", "ast_err")
            )
        )
        self.assertTrue(all(float(r["ast_err"]) > 0 for r in obs))
        n = Counter(r["source_id"] for r in obs)
        self.assertEqual(set(schedule), {r["source_id"] for r in rows("openorbit.tsv")})
        for sid, r in schedule.items():
            self.assertLessEqual(n[sid], int(r["raw"]))
            self.assertEqual(n[sid], int(r["kept"]))
        review = {
            s["name"]
            for s in result("targets")
            if s["match"] == "pass" and int(s["kept_visits"]) >= 13
        }
        coverage = next(r for r in result("coverage") if r["group"] == "all")
        self.assertEqual(len(review), int(coverage["at_least_13"]))

    def test_schedule_coverage_and_periods(self):
        ref = {s["source_id"] for s in rows("openorbit.tsv") if s["in_release"] == "1"}
        self.assertEqual({s["source_id"] for s in rows("periods.tsv")}, ref)
        motions = {s["hip_id"]: s for s in rows("motion.tsv")}
        self.assertEqual(len(motions), 510)
        for row in rows("hgca.tsv"):
            self.assertTrue(all(motions[row["hip_id"]][k] == val for k, val in row.items()))
        all_ids = set()
        for key, total, n, ok in [
            ("warm", 20, 18, 0),
            ("intermediate", 49, 49, 6),
            ("cold", 15, 15, 0),
        ]:
            part = result(key + "_targets")
            self.assertEqual(len(part), total)
            used = [r for r in part if r["match"] == "pass"]
            all_ids.update((r["name"], r["index"]) for r in part)
            self.assertEqual(len(used), n)
            self.assertTrue(all(int(r["n_gaia"]) >= 13 for r in used))
            self.assertEqual(
                sum(
                    float(r["period_days"]) * 0.8
                    <= float(r["oo_period_days"])
                    <= float(r["period_days"]) * 1.2
                    for r in used
                    if r["oo_period_days"]
                ),
                ok,
            )
            if key == "cold":
                self.assertTrue(all(float(s["span_per_orbit_gaia"]) < 0.41 for s in used))
                self.assertEqual(sum(float(s["span_per_orbit_rv"]) >= 1.0 for s in used), 7)
                self.assertEqual([s["name"] for s in used if s["oo_period_days"]], ["145675"])
        self.assertEqual(len(all_ids), 84)

    def test_coverage_ledger(self):
        matched = [s for s in result("targets") if s["match"] == "pass"]
        ready = [s for s in matched if int(s["kept_visits"]) >= 13]
        self.assertEqual(len(ready), 490)
        self.assertEqual(sum(int(s["kept_visits"]) for s in matched), 36512)
        self.assertEqual(sum(int(s["rv_epochs"]) for s in ready), 84612)
        self.assertEqual(sum(int(s["kept_visits"]) for s in ready), 36502)
        self.assertEqual(sum(s["in_parent"] == "1" for s in matched), 348)
        self.assertEqual(sum(s["in_837"] == "1" for s in matched), 5)
        removed = next(
            r
            for r in result("stability")
            if r["condition"] == "exclude_448"
            and float(r["lower"]) == 0.3
            and float(r["upper"]) == 20
        )
        self.assertEqual([int(removed[k]) for k in ("inside", "central", "outside")], [14, 5, 13])

    def test_model(self):
        self.assertAlmostEqual(central_probability(1.0, [1, 1, 1]), 1 / 3)
        self.assertAlmostEqual(central_probability(2.0, [1, 1, 1]), 0.436625, places=6)
        for count in (4, 34, 150, 200):
            p0, p1 = 1 / 3, central_probability(2.0, [1, 1, 1])
            k, alpha, pwr = power(count, p0, p1)

            def tail(n, c, p):
                return math.fsum(
                    math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(c, n + 1)
                )

            self.assertAlmostEqual(alpha, tail(count, k, p0), 12)
            self.assertAlmostEqual(pwr, tail(count, k, p1), 12)
            self.assertLessEqual(alpha, 0.05)
            self.assertGreater(tail(count, k - 1, p0), 0.05)


if __name__ == "__main__":
    unittest.main()
