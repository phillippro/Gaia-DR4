"""Checks on follow-up estimators and archived numerical products."""
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from kepler_fit import HD, INPUT, OUT, Target
from orbit_checks import CASES, included
from forecast_rv import rv_orbit, information, get_draws
from visit_design import score_validation
from posterior import derive, read
from sample import MODES


def table(key):
    return pd.read_table(OUT / (key + ".tsv"), float_precision="round_trip")


class Methods(unittest.TestCase):
    def test_validation(self):
        rng = np.random.default_rng(9385)
        n = 20000
        e = rng.normal(size=n)
        d = 8.0 * e + rng.normal(size=n) * 2.0
        # Analytic conditional variance in a normal model.
        truth = 1.0 - np.sqrt((4.0 + 18.0) / (64.0 + 4.0 + 18.0))
        direct = information(e, d, 3.0)["fractional_sd_gain"]
        cv = score_validation(e, d, 3.0, np.arange(n) % 2 == 1)
        self.assertLess(abs(truth - cv), 0.02)
        self.assertLess(abs(truth - direct), 0.02)
        self.assertAlmostEqual(
            cv, score_validation(e + 0.3, d - 35.0, 3.0, np.arange(n) % 2 == 1), places=9
        )
        with self.assertRaises(ValueError):
            score_validation(e, d, 3.0, np.ones(n, bool))

    def test_pilot_ensemble(self):
        for tag in CASES:
            for hd in HD:
                if not included(tag, hd):
                    continue
                x, info = read(INPUT / "chains", tag, hd)
                samples = get_draws(INPUT / "draws", tag, hd)
                self.assertEqual(len(samples), len(info))
                self.assertEqual(x.shape[1:3], (600, 48))
                for p, b in zip(samples, info):
                    self.assertEqual(p.shape, (8192, 16))
                    self.assertTrue(np.all(np.isfinite(p)))
                    self.assertTrue(np.all((p[:, 1] >= 0.0) & (p[:, 1] < 1.0)))
                    self.assertTrue(0.0 < b["accept"] < 1.0)
                    self.assertTrue((abs(p[:, 5]) < 1.0).all())

    def test_reference(self):
        a = table("importance")
        self.assertEqual(len(a), 36)
        self.assertTrue(a.n.eq(65536).all())
        self.assertTrue(a.ess.gt(8000.0).all())
        self.assertTrue(a["shape"].lt(0.7).all())
        self.assertTrue(a.max_weight.lt(0.01).all())
        v = a.groupby(["mode", "hd"])
        self.assertLess((v.log_int.max() - v.log_int.min()).max(), 0.05)
        for col in ["mj_p50", "period_yr_p50", "e_p50"]:
            ranges = (v[col].max() - v[col].min()) / v[col].mean()
            self.assertLess(max(ranges), 0.03)

    def test_baseline(self):
        a = table("sensitivity")
        b = table("history")
        for hd in HD:
            r = a[(a.hd == hd) & (a["mode"] == "updated") & (a.variant == "reference")].iloc[0]
            x = b[(b.hd == hd) & (b.frame == 0.05) & (b.replicate == -1)].iloc[0]
            self.assertGreater(x.ess_fraction * x.n, 300.0)
            self.assertLess(abs(x.mj_p50 / r.mj_p50 - 1.0), 0.02)
            self.assertLess(abs(x.period_yr_p50 / r.period_yr_p50 - 1.0), 0.02)
            self.assertLess(abs(x.e_p50 - r.e_p50), 0.005)
        u = a[(a["mode"] == "updated") & (a.variant == "reference")].set_index("hd")
        self.assertGreater(u.loc[26161, "mj_p025"], 20.0)
        self.assertLess(u.loc[33636, "au_p975"], 5.0)
        self.assertGreater(u.loc[68988, "in_both"], 0.99)

    def test_holdout(self):
        a = table("later_velocities")
        r = table("time_test")
        self.assertEqual(len(a), 27)
        self.assertTrue((r.heldout.to_numpy() == [22, 1, 4]).all())
        self.assertEqual(a.outside95.sum(), 4)
        self.assertTrue((r.cut < r["first"]).all())
        counts = a.groupby("hd").outside95.sum()
        np.testing.assert_equal(r.outside95.to_numpy(), counts.loc[r.hd].to_numpy())

    def test_season(self):
        r = table("visits")
        q = table("visits_validation")
        z = table("forecast")
        self.assertTrue((r.rms_sd <= r.prior_sd + 1.0e-8).all())
        self.assertTrue((r.fractional_sd_gain >= -1.0e-8).all())
        cuts = (r["mode"] == "updated") & (r.coherent == 0) & (r.pair < 5)
        cols = ["hd", "jd1", "jd2", "per_visit"]
        a = r[cuts].set_index(cols)
        b = z[(z["mode"] == "updated") & (z.year1 == 2027)].set_index(cols)
        self.assertEqual(len(a), 45)
        np.testing.assert_allclose(a.rms_sd, b.loc[a.index].rms_sd, atol=1.0e-9)
        s = q[
            (q.hd == 68988)
            & (q.pair == 4)
            & (q.per_visit == 6.0)
            & (q["mode"] == "updated")
            & (q.coherent == 0)
        ]
        self.assertEqual(len(s), 3)
        self.assertTrue(s.validation_gain.between(0.42, 0.45).all())


if __name__ == "__main__":
    unittest.main()
