"""Boundary, hold, join and release tests. Run this file with Python 3.9+."""
import unittest
from unittest.mock import patch

import verify
from review import agrees, flag, period_tests, sky_test, trend_tests, unlabelled


def example():
    return dict(half_delta_BIC="10", original_P_days="100", rv_period_days="100",
                joint_MA0_days="100", joint_MA1_days="101", gaia_cycles_RV="1.5",
                gaia_dlogL_original_orbit="10", burst_tail="0.01", month_tail="0.01",
                cv_reduction="0.01", acc_burst_tail="0.01", acc_month_tail="0.01",
                acc_cv_reduction="0.001", curve_burst_tail="0.01", curve_month_tail="0.01",
                curve_cv="0.001", curve_boundary="False", trend_score="10",
                has_input_label="False", has_gaia_period="False", best_optimizer_success="True",
                null_optimizer_success="True")


class SelectionTests(unittest.TestCase):
    def test_periodic_limits(self):
        self.assertTrue(period_tests(example(), True)["review"])
        for key, value in (("half_delta_BIC", 9.999), ("gaia_dlogL_original_orbit", 9.999),
                           ("gaia_cycles_RV", 1.499), ("original_P_days", 105),
                           ("joint_MA1_days", 105.01), ("acc_cv_reduction", 0),
                           ("cv_reduction", -0.1), ("burst_tail", 0.0101),
                           ("acc_month_tail", 0.0101)):
            with self.subTest(key=key):
                row = example()
                row[key] = str(value)
                self.assertFalse(period_tests(row, True)["review"])

    def test_relative_period_convention(self):
        self.assertFalse(agrees(105, 100))
        self.assertTrue(agrees(100, 105))
        with self.assertRaises(ValueError):
            agrees(15, 0)

    def test_missing_is_not_evidence(self):
        with self.assertRaises(ValueError):
            flag("")
        for bad in ("nan", "inf", "", "-0.1", "1.1"):
            with self.assertRaises(ValueError):
                sky_test(dict(example(), month_tail=bad), "")

    def test_no_rv_alert(self):
        self.assertFalse(period_tests({"half_delta_BIC": "11"}, False)["review"])

    def test_trend_has_separate_requirements(self):
        row = dict(example(), gaia_cycles_RV="0.1", half_delta_BIC="-10")
        self.assertTrue(trend_tests(row)["dual_trend"])
        for key, value in (("curve_boundary", "True"), ("curve_burst_tail", "0.011"),
                           ("curve_cv", "0"), ("trend_score", "9.99")):
            self.assertFalse(trend_tests(dict(row, **{key: value}))["dual_trend"])

    def test_literature_is_post_selection(self):
        self.assertTrue(unlabelled(dict(example(), eu_match="NAME_AND_POSITION")))
        self.assertFalse(unlabelled(dict(example(), has_input_label="True")))
        self.assertFalse(unlabelled(dict(example(), null_optimizer_success="False")))

    def test_preserve_large_ids_and_reject_duplicates(self):
        rows = [{"source_id": "3847128380281953664"}, {"source_id": "3847128380281953665"}]
        self.assertEqual(len(verify.index(rows, "source_id")), 2)
        with self.assertRaises(ValueError):
            verify.index(rows + rows[:1], "source_id")


class ReleaseTests(unittest.TestCase):
    def test_release_and_holds(self):
        verify.verify_files(verify.ROOT)
        args = verify.verify_observed(verify.ROOT)
        self.assertEqual(verify.find_target("WASP-107", *args)["reason"], "IDENTITY_HOLD")
        self.assertNotIn("P_days", verify.find_target("HD 168525", *args))
        result = verify.find_target("3847128380281953664", *args)
        self.assertEqual(result["screen"]["target"], "HIP48411")
        self.assertEqual(result["follow_up"]["review"], "PERIOD")
        verify.verify_followup(verify.ROOT)

    def test_swapped_target_is_detected(self):
        read = verify.rows

        def changed(root, name):
            data = read(root, name)
            if name == "follow_up.csv":
                data[0]["target"] = data[1]["target"]
            return data

        with patch.object(verify, "rows", changed):
            with self.assertRaisesRegex(ValueError, "Bad join"):
                verify.verify_observed(verify.ROOT)

    def test_simulation_replay(self):
        self.assertEqual(verify.verify_simulations(verify.ROOT), (995, 3951, 125))


if __name__ == "__main__":
    unittest.main()
