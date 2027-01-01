"""Small, deterministic numerical checks. No orbit fitting is required."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import grids
import inference as inf
import quadrature as q
from compare import one, read


class Grids(unittest.TestCase):
    def test_archived_likelihoods(self):
        ref = grids.reference()
        results = read("integration")
        self.assertEqual(set(inf.CASES), set(ref["cases"]))
        self.assertEqual(set(c.sample for c in inf.CASES.values()), set(ref["samples"]))
        tested = 0
        for sample in ref["samples"]:
            bank = grids.load(sample)
            self.assertEqual(bank.table.shape[-1], len(bank.rows))
            for name, case in inf.CASES.items():
                if case.sample != sample:
                    continue
                # Retained numerical checkpoints span the four samples
                # presented in the interactive comparison.
                for label, check in ref["cases"][name].items():
                    law_name, trend = label.rsplit("_", 1)
                    law = inf.MODELS.index(law_name)
                    spec = case.spec(law)
                    if trend == "constant":
                        spec = spec.base()
                    self.assertIn(trend, ("constant", "trend"))
                    z = np.array(check["z"])
                    self.assertEqual(z.shape[1], spec.dim)
                    weights, host_logs, _ = q.evaluate(bank, spec, z, np.array(check["log_ratio"]))
                    self.assertEqual(host_logs.shape, (len(z), len(bank.rows)))
                    np.testing.assert_allclose(weights, check["log_weight"], rtol=2e-10, atol=2e-8)
                    scores = check["log_evidence"]
                    tab = one(results, case=name, model=law_name, trend=spec.slope)
                    self.assertEqual(len(scores), int(tab["scrambles"]))
                    self.assertAlmostEqual(logsumexp(scores)-np.log(len(scores)), float(tab["log_Z"]), 10)
                    tested += 1
            del bank
        self.assertEqual(tested, 16)

    def test_grid_shape_and_orbit_lookup(self):
        bank = inf.load_bank(inf.CASES["checked_forecast"])
        self.assertEqual(bank.table.shape, (2, 129, 95, 3, 15))
        self.assertEqual(bank.collapsed.table.shape, (2, 129, 1, 3, 15))
        with self.assertRaises(ValueError):
            inf.load_bank(inf.Case("checked82", predictor="mean"))

    def test_reference_law(self):
        import orbits as o
        from scipy.integrate import quad
        self.assertAlmostEqual(o.cold_weight(o.S5), .25, 10)
        self.assertAlmostEqual(quad(o.reference, 0., np.pi)[0], 1., 10)
        self.assertAlmostEqual(quad(o.reference, 0., np.deg2rad(o.JS))[0], .05, 10)
        self.assertAlmostEqual(quad(o.reference, 0., np.deg2rad(15.))[0], o.F15, 10)

    def test_run_settings(self):
        self.assertEqual(inf.CURVE_CASES, {r["case"] for r in read("curves")})
        for row in read("cases"):
            name = row["case"]
            self.assertEqual(inf.CASES[name].sample, row["sample"])
            m, replicates, pilot = inf.specs(name)
            self.assertEqual((replicates*2**m, replicates, 2**pilot),
                             tuple(int(row[k]) for k in ("points", "replicates", "pilot")))

    def test_null_is_nested(self):
        bank = inf.load_bank(inf.CASES["checked_forecast"])
        rng = np.random.default_rng(67314)
        for law in (0, 1):
            spec = inf.CASES["checked_forecast"].spec(law)
            z = rng.normal(size=(8, spec.dim))
            j = 1 + 2*law
            z[:, j] = 0
            slope = spec.transform(z)
            null = spec.base().transform(np.delete(z, j, axis=1))
            np.testing.assert_allclose(slope.evaluate(bank), null.evaluate(bank), atol=1e-11, rtol=1e-10)
            np.testing.assert_allclose(slope.cdf([.1, .4], 15.), null.cdf([.1, .4], 15.))
            self.assertTrue(np.all(slope.b == 0.0))

    def test_deficit_region(self):
        import deficit
        a = deficit.SOLAR["total"]
        w = deficit.SOLAR["weight"]
        e, tilt, area = deficit.region(a, w, order=20)
        left, right = (np.sqrt(1-e**2)*[w, 1.-w]).T
        h = np.hypot(left + right*np.cos(np.deg2rad(tilt)),
                     right*np.sin(np.deg2rad(tilt)))
        np.testing.assert_allclose(1.-h, a, rtol=0, atol=1e-14)
        self.assertTrue(np.all(area>0))
        import orbits as o
        ecc, _, weights = deficit.region(a, w)
        bound = (o.ecc_ratios(ecc)*weights[:, None]).sum(axis=0)
        for law in (0,1):
            par, wt = deficit.estimates(law)
            self.assertAlmostEqual(float(wt.sum()),1.,11)
            sample = par.sub(slice(None,None,199))
            z = deficit.probability(sample)
            z2 = deficit.probability(sample, order=64)
            np.testing.assert_allclose(z, z2, rtol=0., atol=2e-5)
            # A tilt can only increase the deficit at fixed eccentricities.
            # Both thresholds are bounded by the total-deficit eccentricity region.
            upper = sample.w @ bound
            self.assertTrue(np.all(z <= upper+1e-12))
            self.assertTrue(np.all(deficit.probability(sample,coplanar=True) <= upper+1e-12))

    def test_slope_prediction_direction(self):
        # Positive b broadens the angle law or increases the broad component.
        rng = np.random.default_rng(8150)
        for law in (0, 1):
            spec = inf.CASES["checked"].spec(law)
            p = spec.transform(rng.normal(size=(100, spec.dim)))
            a, b = p.cdf([.1, .4], 15.).T
            self.assertTrue(np.all((b-a)*p.b <= 1e-13))


if __name__ == "__main__":
    unittest.main()
