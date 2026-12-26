"""Offline regression checks. No third-party dependencies."""
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import replay
from visits import (Band, Visit, controls_and_injections, describe, group_visits,
                    reference, window)


def sample(t, flux=100, error=1):
    return dict(mjd=t, g_flux=flux, g_flux_error=error, bp_flux="", rp_flux="",
                bp_flux_error="", rp_flux_error="")


class TestVisits(unittest.TestCase):
    def test_anchor_order_and_error_floor(self):
        groups = group_visits([sample(1.01), sample(.9, 105), sample(0, 95), sample(1.)])
        self.assertEqual([v.n for v in groups], [2, 2])
        self.assertAlmostEqual(groups[0].g.flux, 100)
        self.assertAlmostEqual(groups[0].g.err, 5)
        self.assertAlmostEqual(groups[1].g.err, 1/math.sqrt(2))
        self.assertEqual(groups[0].color(), (None, None))
        with self.assertRaises(ValueError):
            group_visits([sample(5, error=0)])

    def test_score_and_window_boundaries(self):
        ref = reference([Visit(i, 1, Band(10, 3)) for i in range(8)])
        test = [Visit(i, 1, Band(35, 4)) for i in (55, 145, 145.001)]
        self.assertEqual(len(window(test, 100)), 2)
        self.assertAlmostEqual(ref.score(test[0]), 5)
        self.assertIsNone(describe(test, None, 100)["max_score"])
        self.assertIsNone(describe([], ref, 100)["max_score"])
        self.assertIsNone(reference(test))

    def test_controls_leave_out_entire_window_and_count_empty_slots(self):
        baseline = [Visit(t, 1, Band(100, 1)) for t in range(9)]
        baseline += [Visit(225, 1, Band(100, 1))]
        controls, sims = controls_and_injections("fake", baseline, 270, 10)
        self.assertEqual([r["n_ref"] for r in controls], [9, 10, 1])
        self.assertEqual([r["usable"] for r in controls], [1, 1, 0])
        self.assertEqual(sims[0]["rate_one"], 0)
        self.assertEqual(sims[-1]["rate_one"], .5)
        self.assertEqual(sims[-1]["rate_one_sampled"], 1)
        self.assertEqual(sims[-1]["rate_two"], 0)


class TestSnapshot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        replay.verify_snapshot()
        cls.tables = replay.build()
        cls.rows = {r["target_id"][:5]: r for r in cls.tables["targets"] if r["category"] == replay.AGN}

    def test_all_archived_rows_and_ids(self):
        vs = self.tables["visits"]
        self.assertEqual((len(vs), sum(v["n_transits"] for v in vs)), (515, 963))
        self.assertEqual(len({v["source_id"] for v in vs}), 15)
        self.assertEqual(len(self.tables["targets"]), 21)
        self.assertEqual(len([r for r in self.tables["targets"] if r["status"] == "no_catalog_match"]), 6)
        self.assertIn("3565784211097202688", [v["source_id"] for v in vs])
        pairs = self.tables["gw_pairs"]
        self.assertEqual((len(pairs), len({p["gw_id"] for p in pairs})), (26, 18))
        self.assertEqual(sum(p["original_pair"] for p in pairs), 12)
        self.assertEqual(sum(int(p["in_table2_3d"]) for p in pairs), 12)
        self.assertEqual(sum(int(p["in_table3_2d"]) for p in pairs), 25)

    def test_coverage_and_distinct_peak(self):
        missed = {k for k, r in self.rows.items() if r["max_score"] is None}
        self.assertEqual(missed, {"J0534", "J1204", "J1543", "J1435"})
        self.assertTrue(all(self.rows[k]["n_equal_or_higher"] is None for k in missed))
        self.assertEqual(self.rows["J1249"]["n_visits"], 1)
        self.assertAlmostEqual(self.rows["J1249"]["max_score"], 2.8405, places=4)
        self.assertEqual(self.rows["J1409"]["n_above5"], 3)
        self.assertEqual(self.rows["J1636"]["n_above5"], 1)
        self.assertEqual(len(self.tables["sensitivity"]), 144)

    def test_total_light(self):
        grbs = [v for v in self.tables["visits"] if v["target_id"].startswith("GRB")]
        self.assertEqual(len(grbs), 4)
        self.assertTrue(all(v["score"] is None for v in grbs))
        self.assertIsNone(grbs[-1]["bp_rp"])
        change, = self.tables["grb_changes"]
        self.assertEqual(change["target_id"], "GRB171205A_SN2017iuk")
        self.assertAlmostEqual(change["delta_g"], .98296, places=5)
        self.assertAlmostEqual(change["delta_g_err"], .016526, places=6)
        self.assertAlmostEqual(change["dt_rest_d"], change["dt_obs_d"]/1.0368)

    def test_positions_require_two_coordinates(self):
        positions = {r["instrument"]: r for r in self.tables["position_checks"]}
        self.assertTrue(all(r["gaia_direct_arcsec"] is None for r in positions.values()))
        self.assertAlmostEqual(positions["VLA"]["center_offset_arcsec"], 0)
        self.assertLess(positions["VLBA"]["gaia_min_arcsec"], .01)
        self.assertGreater(positions["VLBA"]["gaia_max_arcsec"], 1)
        self.assertGreater(positions["GROND"]["center_offset_arcsec"], 1)

    def test_simulations(self):
        sims = self.tables["injections"]
        main = [r for r in sims if r["grid_shift_d"] == 0 and r["brightening_mag"] == 1]
        self.assertEqual([sum(r[k] for r in main) for k in ("n_windows", "n_sampled", "n_one", "n_two")],
                         [210, 182, 98, 38])
        for key in self.rows:
            for shift in (0, 45):
                batch = [r for r in sims if r["target_id"].startswith(key) and r["grid_shift_d"] == shift]
                for col in ("n_one", "n_two"):
                    values = [r[col] for r in batch]
                    self.assertEqual(values, sorted(values))
                    self.assertEqual(values[0], 0)
                self.assertTrue(all(r["n_two"] <= r["n_one"] <= r["n_sampled"] for r in batch))

    def test_exact_replay(self):
        for name, rows in self.tables.items():
            self.assertEqual(replay.encode(rows), (replay.ROOT / "results" / (name + ".csv")).read_bytes())
        with tempfile.TemporaryDirectory() as dest:
            work = Path(dest)
            for name in (replay.TARGETS, replay.SUMMARY, replay.TRANSITS):
                (work / name).write_bytes((replay.DATA / name).read_bytes())
            path = work / replay.TRANSITS
            path.write_text(path.read_text() + path.read_text().splitlines()[1] + "\n")
            with self.assertRaisesRegex(ValueError, "repeated transit"):
                replay.build(work)
