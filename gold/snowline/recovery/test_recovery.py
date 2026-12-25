"""Offline checks on both the frozen data and small cases with known answers."""
import math
import unittest

import pandas as pd

from analyze import (HERE, band, catalogue, classify, forward_table, matched_rates,
                     membership_table, pilot, trial_table)


class RecoveryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = pilot(HERE / "pilot.csv.gz")
        cls.s = catalogue(HERE.parent / "Snowline_OpenOrbit_repro.zip")

    def test_boundaries_and_period_cancellation(self):
        self.assertEqual(band([-.226, -.225, -.075, .075, .225]).tolist(),
                         ["below", "inner", "centre", "outer", "above"])
        data = pd.DataFrame({"host_msun": [.6, .8, 1., 1.4], "mass_mj": [5., 9., 12., 19.],
                             "days": [365.25 * 2.7**1.5] * 4})
        x = classify(data)
        self.assertEqual(list(x.host_bin), ["low", "mid", "high", "high"])
        self.assertTrue(x.period.eq("centre").all())
        self.assertEqual(list(x.linear), ["outer", "centre", "centre", "inner"])

    def test_reference_counts_and_ids(self):
        m = membership_table(self.s).set_index(["sample", "host_bin"])
        self.assertEqual(list(m.loc[("zero", "all")]), [461, 175, 81, 83, 122, 256, 258, 222])
        self.assertEqual(m.loc[("bit4_set", "all"), "period_centre"], 647)
        self.assertEqual(m.loc[("zero_outside_gold", "all"), "hosts"], 257)
        self.assertEqual(m.loc[("zero_nss_agree", "all"), "hosts"], 309)
        s = self.s[self.s["flags"] == 0]
        self.assertEqual(s.loc[s.a_au >= 5, "source_id"].tolist(), [1898472649751867264])
        self.assertEqual(s.groupby("linear").size()[["inner", "centre", "outer"]].tolist(),
                         [92, 256, 74])

    def test_trial_denominators(self):
        t = trial_table(self.d)
        self.assertTrue((t.p1 <= t.p5).all() and (t.p5 <= t.detected).all())
        for _, part in t[t["sample"] == "all"].groupby(["model", "noise"]):
            self.assertEqual(part.trials.sum(), 11974)
        outer = t.query("sample == 'all' and model == 'linear' and band == 'outer' and noise == 'empirical'")
        self.assertEqual(outer[["trials", "detected", "p5", "p1"]].values.tolist(),
                         [[1710, 145, 38, 12]])
        self.assertTrue((self.d.empirical_hit.gt(0) & self.d.empirical_det.eq(0)).any())

    def test_equal_host_weight_and_missing_bands(self):
        x = pd.DataFrame({"source_id": [1, 1, 1, 2, 2, 3], "region": ["a"] * 6,
                          "linear": ["inner", "inner", "outer", "inner", "outer", "inner"]})
        for noise in ["synthetic", "empirical"]:
            for metric in ["det", "p5", "p1"]:
                x[noise + "_" + metric] = [1, 1, 0, 0, 0, 1]
        r = matched_rates(x, "linear", ["inner", "outer"])
        self.assertEqual(len(r), 2)
        self.assertEqual(r["empirical_p5"]["inner"].mean(), .5)
        r = matched_rates(self.d, "linear", ["inner", "centre", "outer"])
        self.assertEqual(len(r), 351)
        self.assertAlmostEqual(r["empirical_p5"]["outer"].mean(), .0171261154167137)

    def test_fixed_period_scenario_independent_sum(self):
        # Integrate the retained cells directly with scalar math and exact period bounds.
        total = count_linear = count_period = 0.
        for row in self.d.itertuples():
            if not (row.empirical_det and row.empirical_hit > 0):
                continue
            period = row.days
            for left, right in zip([10, 100, 365.25, 1000, 2000], [100, 365.25, 1000, 2000, 4000]):
                if left <= period < right:
                    width = math.log(right/left)
                    break
            scale = 365.25 * 2.7**1.5
            w = width * math.log(13 if row.mass_mj < 13 else 80/13) / row.n_geom
            w *= 1 + math.exp(-.5 * (math.log10(period/scale)/.1125)**2)
            total += w
            centre = scale * math.sqrt(row.host_msun**3 / (row.host_msun + row.mass_mj/1047.35))
            if 10**(-.1125) <= period/centre < 10**.1125:
                count_linear += w
            if 10**(-.1125) <= period/scale < 10**.1125:
                count_period += w
        result = forward_table(self.d).set_index(["scenario", "sample", "stage"])
        r = result.loc[("period", "all", "empirical_p5")]
        self.assertAlmostEqual(r.linear_share, count_linear/total)
        self.assertAlmostEqual(r.period_share, count_period/total)
        self.assertTrue((result.effective_hosts <= result.hosts + 1e-10).all())


if __name__ == "__main__":
    unittest.main()
