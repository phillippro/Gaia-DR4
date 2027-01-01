"""Independent cross-checks of published tables. Python standard library only."""
import json
import math
from pathlib import Path
from itertools import combinations
from statistics import stdev
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from compare import ROOT, one, read, rows, pole, separation, reference
from power import estimates, log_second_moment


class Snapshot(unittest.TestCase):
    def test_direction(self):
        for i in (0, 35, 90, 150, 180):
            a = pole(i, 108)
            self.assertAlmostEqual(separation(a, a), 0)
            self.assertAlmostEqual(separation(a, pole(180-i, 288)), 180)
        # A node change alone need not produce the supplementary mutual angle.
        self.assertAlmostEqual(separation(pole(22, 0), pole(35, 0)), 13)
        self.assertAlmostEqual(separation(pole(22, 0), pole(35, 180)), 57)

    def test_solar_pair(self):
        s = reference()
        self.assertAlmostEqual(s["tilt"], 1.251865292, 8)
        self.assertAlmostEqual(s["x"], .05386179, 10)
        self.assertAlmostEqual(s["total"], s["eccentricity"] + s["inclination"], 12)
        self.assertLess(s["ratio"], s["maximum"])
        for metric, key in (("actual", "ratio"), ("maximum", "maximum")):
            row = one(read("amd_solar"), metric=metric, reference="J2000")
            self.assertAlmostEqual(s[key], float(row["median"]), 9)
        for model in ("half_normal", "two_fisher"):
            d = one(read("total_deficit"), case="checked", source="trend", epoch="J2000",
                    statistic="solar_weight", model=model)
            self.assertAlmostEqual(s["total"], float(d["reference"]), 11)
            test = one(read("eight_ceiling"), case="checked", group="pair", epoch="J2000",
                       score="total", model=model)
            self.assertAlmostEqual(float(test["median"]), float(d["median"]), 9)

    def test_rosters(self):
        data = read("checked", "inputs")
        checks = read("orbit_checks")
        self.assertEqual({r["orbit"] for r in data}, {r["orbit"] for r in checks})
        self.assertEqual(len(checks), 84)
        for case in read("cases"):
            group = rows(data, sample=case["sample"])
            self.assertEqual(len(group), int(case["n"]))
            self.assertEqual(len({v["host"] for v in group}), len(group))
            for key in ("n_rv", "n_gaia", "hip"):
                self.assertEqual(sum(int(v[key]) for v in group), int(case[key]))
        for v in data:
            self.assertEqual(int(v["states"]), 64)
            d = one(checks, orbit=v["orbit"])
            for key in ("host", "pair", "warning", "states"):
                self.assertEqual(v[key], d[key])
        primary = rows(data, sample="checked82")
        self.assertEqual([sum(int(v[k]) for v in primary) for k in ("n_rv", "n_gaia", "hip")],
                         [9592, 6425, 59])
        self.assertEqual(sum(int(one(checks, orbit=v["orbit"])["draws"]) for v in primary), 3960000)
        self.assertEqual({v["host"] for v in primary if v["warning"] == "1"}, {"HD34445", "HD133131A"})
        self.assertEqual({v["host"] for v in rows(data, sample="checked70")},
                         {v["host"] for v in primary if float(v["listed_max_MJ"]) <= 13.})
        same, catalogue = [{v["host"]: v["orbit"] for v in rows(data, sample=k)}
                           for k in ("checkedSame62", "checked62")]
        self.assertEqual(set(same), set(catalogue))
        self.assertEqual(sum(same[k] != catalogue[k] for k in same), 2)

    def test_prediction_and_intervals(self):
        results, deleted, intervals = map(read, ("results", "deletions", "intervals"))
        self.assertEqual(len(results), 24)
        self.assertEqual({v["case"] for v in results}, {r["case"] for r in read("cases")})
        for row in results:
            args = dict(case=row["case"], model=row["model"])
            block = rows(deleted, **args)
            self.assertEqual(len(block), int(row["n"]))
            self.assertEqual(len({v["host"] for v in block}), len(block))
            differences = [float(v["score_trend"])-float(v["score_constant"]) for v in block]
            self.assertAlmostEqual(math.fsum(differences), float(row["delta_elpd"]), 9)
            self.assertAlmostEqual(math.sqrt(len(block))*stdev(differences), float(row["elpd_se"]), 9)
            self.assertEqual(sum(d > 0 for d in differences), int(row["win_hosts"]))
            for metric in ("Fjs_solar", "delta15"):
                point = one(intervals, metric=metric, trend=True, **args)
                for tag, suffix in [("lo", "_lo"), ("median", ""), ("hi", "_hi")]:
                    self.assertAlmostEqual(float(row[metric+suffix]), float(point[tag]), 11)
            if row["case"] == "checked":
                self.assertLess(float(row["delta15_lo"]), 0.)
                self.assertGreater(float(row["delta15_hi"]), 0.)
                self.assertLess(float(row["Fjs_solar_lo"]), .05)
                self.assertGreater(float(row["Fjs_solar_hi"]), .05)

    def test_replay_comparison(self):
        from check_replay import compare_table, KEYS
        for name in KEYS:
            table = read(name)
            self.assertEqual(compare_table(name, table, table[::-1]), (0, 0., None))
            with self.assertRaises(ValueError):
                compare_table(name, table, table[:-1])
            with self.assertRaises(ValueError):
                compare_table(name, table, table + table[:1])
        tab = read("results")[:1]
        self.assertEqual(compare_table("results", tab, [dict(tab[0], Fjs_solar="0.5")])[0], 1)
        with self.assertRaises(ValueError):
            compare_table("results", tab, [dict(tab[0], Fjs_solar="nan")])

    def test_source_identifiers(self):
        primary = rows(read("checked", "inputs"), sample="checked82")
        sources = read("sources", "inputs")
        hip = {r["host"]: r["hip"] for r in read("hip_java_audit")}
        self.assertEqual(len(sources), 82)
        self.assertEqual(len({r["gaia_dr4_source_id"] for r in sources}), 82)
        self.assertEqual(sum(int(r["n_ccd"]) for r in sources), 56477)
        for r in primary:
            s = one(sources, host=r["host"])
            self.assertEqual(s["hip_used"], hip.get(r["host"], ""))
            self.assertTrue(s["gaia_dr4_source_id"].isdigit())
            for k in ("pair", "n_rv", "n_gaia"):
                self.assertEqual(r[k], s[k])
            self.assertTrue(5*int(s["n_gaia"]) <= int(s["n_ccd"]) <= 9*int(s["n_gaia"]))
            counts = [int(g.rsplit("=", 1)[1]) for g in s["rv_nights_by_group"].split("|")]
            self.assertGreaterEqual(min(counts), 2)
            self.assertEqual(sum(counts), int(s["n_rv"]))
            self.assertTrue(s["rv_sources"])

    def test_hipparcos(self):
        audit = read("hip_java_audit")
        hosts = {r["host"] for r in read("checked", "inputs")
                 if r["sample"] == "checked82" and r["hip"] == "1"}
        self.assertEqual({r["host"] for r in audit}, hosts)
        self.assertEqual(len(hosts), 59)
        self.assertEqual([sum(int(r[k]) for r in audit) for k in ("local_n","n","rejected","local_flag","flag")],
                         [6093, 6072, 21, 15, 0])
        for r in audit:
            self.assertEqual(int(r["n"])+int(r["rejected"]), int(r["nres"]))
            self.assertEqual(int(r["rejected"]) > 0, r["local_flag"] == "1")
            self.assertLess(abs(float(r["epoch_error"])), 1e-9)
            self.assertLessEqual(float(r["partials"]), .1)
        fits = read("hip_java_likelihood")
        self.assertEqual(sum(int(r["draws"]) for r in fits), 2480000)
        self.assertEqual({r["host"] for r in fits}, hosts)
        self.assertLess(max(float(r[key]) for r in fits
                            for key in ("image_error", "rv_error", "sky_error")), 1e-5)
        runs = read("hip_java_results")
        self.assertEqual(len(runs), 14)
        assignment = read("hip_java_assignments")
        for r in runs:
            settings = rows(assignment, method=r["method"])
            self.assertEqual({q["host"] for q in settings}, hosts)
            for key in ("hip", "residual"):
                self.assertEqual(sum(int(q[key]) for q in settings), int(r[key]))
        self.assertEqual(sum(int(q["residual"]) for q in rows(assignment, method="screened")), 57)
        self.assertGreater(min(float(q["ess"]) for q in read("hip_java_integration")), 39000)

    def test_unique_omission(self):
        hosts = sorted(r["host"] for r in read("hip_java_audit"))
        tests = read("hip_java_pairs")
        self.assertEqual(len(tests), 1711)
        self.assertEqual({tuple(sorted((q["first"],q["second"]))) for q in tests},
                         set(combinations(hosts, 2)))
        close = []
        for r in tests:
            lower, num, upper = (float(r[k]) for k in ("loss_min", "loss", "loss_max"))
            self.assertAlmostEqual(float(r["loglike"])-float(r["restricted"]), num, 10)
            self.assertLessEqual(lower, num+1e-10)
            self.assertGreaterEqual(upper, num-1e-10)
            self.assertTrue(upper < 1 or lower > 1)
            if upper < 1:
                close.append((r["first"],r["second"]))
        self.assertEqual(close, [("HD111232", "HD145675")])

    def test_image_checks(self):
        records = read("relative14_orbits")
        baseline, image = [one(records, method=k, law="isotropic") for k in ("old_base","img_base")]
        self.assertEqual(baseline["n_rv"], image["n_rv"])
        self.assertEqual(int(image["n_rv"]), 308)
        self.assertAlmostEqual(float(baseline["psi_median"]), 11.014, 3)
        self.assertAlmostEqual(float(image["psi_median"]), 5.459, 3)
        self.assertLess(float(image["outer_median"]), float(baseline["outer_median"]))
        table = read("wide14_summary")
        changes = read("wide14_comparison")
        events = read("wide14_events")
        self.assertEqual((len(table),len(events),len(changes)), (16,160,80))
        self.assertEqual(sum(int(r["weak"]) for r in events), 62)
        for r in changes:
            a = {k:r[k] for k in ("design","cap","law")}
            for label,field in [("chain","prob_chain"),("independent","prob_ind")]:
                p = float(one(table, method=label, **a)[r["metric"]])
                self.assertAlmostEqual(float(r[field]),p,11)
                if r["cap"] == "nominal" and r["metric"] == "long":
                    self.assertEqual(p,0)
            self.assertAlmostEqual(float(r["prob_chain"])-float(r["prob_ind"]),float(r["difference"]),11)
        for design, n, weak in (("velocities",415,0),("activity",9,1)):
            v = one(events, cap="wide", law="isotropic", design=design, method="chain",metric="long")
            self.assertEqual(int(v["weak"]),weak)
            self.assertAlmostEqual(49152*float(v["prob"]),n,9)
        log = json.loads((ROOT/"inputs/wide14_provenance.json").read_text())["comparison"]
        self.assertEqual(len(log["differences"]),5)
        for point in log["differences"]:
            self.assertEqual(point["metric"],"rhat")
            self.assertLess(abs(point["mac"]-point["astro"]),7.e-6)
            row = read(Path(point["table"]).stem)[point["row_index"]]
            self.assertAlmostEqual(float(row["rhat"]),point["mac"],12)

    def test_power(self):
        table = read("angle_power_bounds")
        self.assertEqual(len(table), 48)
        tested = 0
        for prediction in estimates():
            row = one(table, **{k:prediction[k] for k in ("schedule","floor","angle","method")})
            for k in ("n","sets","best_n"):
                self.assertEqual(int(row[k]), prediction[k])
            for k in ("info","max_power"):
                self.assertAlmostEqual(float(row[k]), prediction[k], 10)
            tested += 1
        self.assertEqual(tested,48)
        self.assertEqual(log_second_moment(0.), 0.)
        self.assertEqual(log_second_moment(1., .05, .05), 0.)


if __name__ == "__main__":
    unittest.main()
