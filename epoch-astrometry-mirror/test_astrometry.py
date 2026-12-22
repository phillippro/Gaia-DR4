"""Numerics, real measurements and a synthetic orbit on the actual scan geometry."""

import json
import unittest
from dataclasses import replace

import numpy as np
import pyarrow as pa

import astrometry as a
import check_astrometry as check


class AstrometryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.nss = check.sample(check.NSS)
        cls.faint = check.sample(check.FAINT)
        cls.cfg = a.settings({})
        cls.s = a.collapse(cls.nss, cls.cfg)
        cls.result = a.analyze(cls.s, cls.cfg)

    def test_single_source(self):
        with self.assertRaises(a.FitError):
            a.run(pa.concat_tables([self.nss, self.nss]))
        with self.assertRaises(a.FitError):
            a.run(pa.concat_tables([self.nss, self.faint]))
        with self.assertRaises(a.FitError):
            a.run(self.faint.drop(["parallax_factor_al"]))

    def test_bad_configuration(self):
        for arg in [
            dict(method="exclude"),
            dict(pmin="nan"),
            dict(pmax=1),
            dict(seed=10),
            dict(threshold=0),
            dict(floor=-1),
            dict(selection="sm"),
            dict(path=""),
        ]:
            with self.assertRaises(a.FitError):
                a.settings(arg)

    def test_sorted_transit_geometry(self):
        s = self.s
        self.assertEqual(s.sid, str(check.NSS))
        self.assertEqual((s.original, len(s.time), sum(s.nccd)), (85, 71, 627))
        self.assertTrue(np.all(np.diff(s.time) > 0))
        self.assertTrue(np.all((s.nccd > 0) & (s.nccd <= 9)))
        self.assertTrue(np.all(s.sig >= 0.1))
        self.assertTrue(np.allclose(s.east**2 + s.north**2, 1, atol=1e-6))
        self.assertGreaterEqual(
            a.collapse(self.nss, a.settings(dict(selection="af"))).nccd.sum(), 627
        )

    def test_gates_and_rank(self):
        with self.assertRaises(a.FitError):
            a.run(self.nss.slice(0, 7))
        with self.assertRaises(a.FitError):
            a.solve(np.ones((10, 2)), np.arange(10), np.ones(10))
        t = self.nss.filter(
            pa.array(
                [
                    str(x) in set(self.s.ids[::6])
                    for x in self.nss["transit_id"].to_pylist()
                ]
            )
        )
        r = a.run(t)
        self.assertIsNone(r["orbit"])
        self.assertEqual(r["periodogram"], [])
        self.assertIn("message", check.holdout(t))

    def test_exact_five_parameter_solution(self):
        s = self.s
        beta = np.array([2.4, -0.23, 5.2, -100, 2.0])
        r = a.analyze(replace(s, y=s.design() @ beta), self.cfg)
        np.testing.assert_allclose(r["five"], beta, atol=1e-10)
        self.assertIsNone(r["orbit"])

    def test_projected_and_scalar_ls_against_direct_regression(self):
        s = self.s
        w = 1 / s.sig**2
        w[3] = 0
        f, p = a.spectrum(s, w, 20, 2000)
        X = s.design()
        _, r, chi, _ = a.solve(X, s.y, w)
        ones = np.ones((len(w), 1))
        chi2 = a.solve(ones, r, w)[2]
        for i in [0, 5, 39, np.argmax(p[:, 0]), -1]:
            ph = f[i] * s.time * 2 * np.pi
            h = np.column_stack((np.sin(ph), np.cos(ph)))
            aug = np.column_stack((X, h * s.east[:, None], h * s.north[:, None]))
            z = np.column_stack((ones, h))
            self.assertAlmostEqual(p[i, 0], 1 - a.solve(aug, s.y, w)[2] / chi, places=9)
            self.assertAlmostEqual(p[i, 1], 1 - a.solve(z, r, w)[2] / chi2, places=9)

    def test_kepler_equation_and_orientation(self):
        m = np.linspace(-70, 70, 2001)
        for e in [0, 0.35, 0.95]:
            E = a.eccentric_anomaly(m, e)
            np.testing.assert_allclose(
                E - e * np.sin(E), (m + np.pi) % a.TAU - np.pi, atol=1e-11
            )
        k = a.elements(np.array([2.0, 0.0, 0.0, -1.0]))
        self.assertAlmostEqual(k["i_deg"], 120)
        self.assertAlmostEqual(k["a_mas"], 2)

    def test_nss_real_data(self):
        r = self.result
        json.dumps(r, allow_nan=False)
        self.assertAlmostEqual(r["orbit"]["period_d"], 55.71746, delta=0.002)
        self.assertAlmostEqual(r["orbit"]["ecc"], 0.6816, delta=0.002)
        self.assertAlmostEqual(r["orbit"]["a_mas"], 1.078, delta=0.003)
        self.assertLess(r["orbit"]["wrms"], 0.05)
        self.assertGreater(r["scalar_peaks"][0]["period_d"], 200)
        self.assertEqual(r["rows"][0][0], self.s.ids[0])

    def test_faint_high_e_warning(self):
        d = a.run(self.faint)
        self.assertEqual(d["n"], 69)
        self.assertLess(d["orbit"]["delta_bic"], 0)
        self.assertTrue(any("偏心率" in w for w in d["warnings"]))
        self.assertAlmostEqual(d["five"][2], -0.02063, delta=0.0001)

    def test_training_does_not_use_later_measurements(self):
        h = a.predictive_check(self.s, self.cfg)
        self.assertEqual((h["n_train"], h["n_test"]), (53, 18))
        self.assertLess(h["test_rms_orbit_mas"], 0.06)
        y = self.s.y.copy()
        y[-1] += 50
        repeat = a.predictive_check(replace(self.s, y=y), self.cfg)
        self.assertEqual(h["train_period_d"], repeat["train_period_d"])
        self.assertGreater(repeat["test_rms_orbit_mas"], 10)

    def test_kepler_injection_and_outliers(self):
        sim = check.injection(self.faint)
        self.assertEqual(sim["clip_outliers"]["removed"], 3)
        self.assertEqual(sim["huber_outliers"]["down"], 3)
        for key in ["clip_outliers", "clean"]:
            for field, tol in [("P", 1), ("e", 0.05), ("a", 0.14), ("i", 5)]:
                self.assertAlmostEqual(
                    sim[key][field], sim["injected"][field], delta=tol
                )


if __name__ == "__main__":
    unittest.main()
