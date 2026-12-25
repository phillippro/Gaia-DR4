"""Checks on the frozen observational data, injection records and small analytic examples."""
import unittest

import numpy as np
import pandas as pd

from analyze_mass import (BASE, CUTS, DEFAULT_ARCHIVE, GROUPS, HERE, MJ, P0, fine_counts,
                          holdout, modal_locations, offsets, outer_coverage, permutation_test, pilot, prepare,
                          raw, samples, select, simulated, stellar_mass_swap, weighted_median)


class MassTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cat, cls.gold = raw(DEFAULT_ARCHIVE)
        cls.s = select(cls.cat, cls.gold)
        cls.cuts = {name: prepare(x, cuts) for name, x, cuts in samples(cls.s, cls.gold)}
        cls.x = cls.cuts[BASE]
        cls.t = pilot(HERE.parent/"recovery/pilot.csv.gz")

    def test_full_cohort_and_band_counts(self):
        x = self.x
        self.assertEqual(len(x), 461)
        self.assertTrue(x.flag_bits.eq(0).all())
        self.assertEqual(len(self.cuts["oo_0.8_23"]), 638)
        original = pd.read_csv(HERE.parent/"recovery/results/hosts.tsv", sep="\t")
        self.assertEqual(set(x.source_id), set(original.source_id[original["flags"] == 0]))
        ref = np.array([[25, 110, 64], [29, 109, 10], [38, 37, 0]])
        n = []
        for g in GROUPS:
            d = x[x.group.eq(g)]
            n.append(np.histogram(d.days/d.p_snow, 10**(1.5*np.array([-.225, -.075, .075, .225])))[0])
        np.testing.assert_array_equal(n, ref)
        h = fine_counts(self.cat)
        self.assertEqual(h.loc[h.in_domain, ["n", "inner", "centre", "outer"]].sum().tolist(),
                         [461, 92, 256, 74])

    def test_gold_distance_and_same_ids(self):
        a, b = self.cuts["gold_5_20"], self.cuts["gold_known_distance"]
        self.assertEqual([len(a), len(b), a.distance_pc.isna().sum()], [447, 358, 89])
        self.assertTrue(a[["mass_mj", "days", "host_msun"]].notna().all().all())
        self.assertEqual(len(self.cuts["oo_paired"]), 309)
        self.assertEqual(set(self.cuts["oo_paired"].source_id), set(self.cuts["nss_paired"].source_id))
        m = stellar_mass_swap(self.x, self.gold)
        self.assertEqual([len(m), m.group_changed.sum(), m.centre_changed.sum()], [204, 43, 22])
        self.assertEqual([m.oo_band.eq("centre").sum(), m.gold_band.eq("centre").sum()], [111, 113])

    def test_mass_boundaries_and_prediction(self):
        x = pd.DataFrame(dict(source_id=range(6), host_msun=[.6, .7, .8, .9, 1., 1.4],
                              days=[P0]*6, mass_mj=range(5, 11)))
        a = prepare(x, CUTS)
        self.assertEqual(a.group.tolist(), ["low", "low", "mid", "mid", "high", "high"])
        np.testing.assert_allclose(offsets(a)[:, 0], 0.)
        np.testing.assert_allclose(a.p_snow, 365.25*np.sqrt((2.7*a.host_msun)**3 /
                                                          (a.host_msun+a.mass_mj/MJ)))
        for model, b in [("period", a), ("linear", prepare(x.assign(days=a.p_snow)))]:
            err, scores = holdout("unit", b)
            best = [r for r in err if r["model"] == model]
            self.assertAlmostEqual(sum(r["mae_log10_period"] for r in best), 0., places=13)
            alternatives = [r for r in err if r["model"] != model]
            self.assertGreater(sum(r["mae_log10_period"] for r in alternatives), .1)
            self.assertEqual(len(scores), 4*4*3)

    def test_held_out_fit_independent_period_calculation(self):
        x = self.x
        err, _ = holdout(BASE, x)
        all_errors = []
        for group in GROUPS:
            test = x.group.eq(group)
            ratio = np.log10(x.days/x.p_snow)
            pred = np.median(ratio[~test])
            v = np.abs(ratio[test]-pred)
            value, = [r["mae_log10_period"] for r in err if r["held_out"] == group and r["model"] == "linear"]
            self.assertAlmostEqual(v.mean(), value)
            all_errors.extend(v)
        self.assertAlmostEqual(np.mean(all_errors), .154470583617073)

    def test_log_density_mode(self):
        # Equal-weight symmetric samples peak halfway in log units. Bootstrap rows pick extremes.
        m, b, _, _ = modal_locations(np.array([-.01, .01]), .075, np.array([[2., 0.], [0., 2.]]))
        self.assertAlmostEqual(m, 1.)
        np.testing.assert_allclose(b, 10**np.array([-.01, .01]))
        from scipy.stats import gaussian_kde
        for g in GROUPS:
            values = np.log10(self.x.loc[self.x.group.eq(g), "days"].values)
            h = .075*1.5
            best, _, grid, dens = modal_locations(values, h)
            ref = gaussian_kde(values, bw_method=h/values.std(ddof=1))
            np.testing.assert_allclose(ref(grid[::25]), dens[::25], rtol=1e-10)
            self.assertLess(abs(best-1400), 35)

    def test_permutation_reference_by_exhaustive_pairs(self):
        t = permutation_test(BASE, self.x, n=200)
        p = self.x.days.to_numpy()
        x = self.x
        m = x.mass_mj.to_numpy()
        d = x.distance_pc.to_numpy()
        hit = np.abs(np.log10(p[None, :]/x.p_snow.to_numpy()[:, None])) < .1125
        for label in ["global", "mass_distance"]:
            r, = [v for v in t if v["shuffle"] == label and v["group"] == "all" and v["half_dex"] == .075]
            allowed = np.ones_like(hit)
            if label == "mass_distance":
                for val, cut in [(m, 10), (d, 100), (d, 200)]:
                    allowed &= (val[None, :] < cut) == (val[:, None] < cut)
            self.assertAlmostEqual(r["expected"], ((hit & allowed).sum(1)/allowed.sum(1)).sum())
            self.assertEqual(r["observed"], 256)

    def test_coverage_and_simulation(self):
        t = self.t
        rows = outer_coverage(t)
        high = rows[rows.group.eq("high") & rows.noise.eq("empirical")].set_index("support")
        self.assertEqual(high.loc["all", ["draws", "detections", "p5"]].tolist(), [722, 22, 1])
        self.assertEqual(high.loc["full_outer", ["draws", "p5"]].tolist(), [354, 1])
        self.assertEqual(weighted_median(np.array([9., 2., 7.]), np.array([1., 6., 2.])), 2.)
        with self.assertRaises(ValueError):
            weighted_median(np.array([2., 4.]), np.array([0., 0.]))
        r = simulated(t)
        q = r[r.scenario.eq("linear_only") & r.stage.eq("empirical_p5")]
        self.assertEqual(q.median_true_days.round().tolist(), [1128., 1280., 1424.])
        self.assertTrue((r.effective_hosts <= r.hosts+1e-8).all())


if __name__ == "__main__":
    unittest.main()
