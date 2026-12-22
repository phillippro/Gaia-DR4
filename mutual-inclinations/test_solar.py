"""Regression and geometry tests for the Solar System comparison."""
import unittest
import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation
from make_design import reduce_design
from solar_population import sample, published, cdf
from solar_recovery import THETA, basis, fit, jac, move, mats, simulate, tilt


class TestSolar(unittest.TestCase):
    def test_hosts(self):
        u = sample()
        self.assertEqual(u.groupby("study").size().to_dict(), dict(H=14, L=34, K=39))
        a = pd.crosstab(u.host, u.study)
        self.assertEqual(len(a), 44)
        self.assertEqual(int((a.sum(axis=1) == 3).sum()), 12)
        self.assertEqual(
            [int(a[x] @ a[y]) for x, y in ["HL", "HK", "LK"]], [13, 13, 29]
        )
        np.testing.assert_array_equal(
            a, pd.read_csv("overlap.csv", index_col=0)[a.columns]
        )

    def test_rates(self):
        for model in ["Fisher", "Rayleigh", "Gaussian"]:
            for width in [0.1, 10, 60]:
                curve = cdf(model, np.linspace(0, 180, 901), width)
                self.assertEqual(curve[0], 0.0)
                self.assertAlmostEqual(curve[-1], 1.0)
                self.assertTrue((np.diff(curve) >= -1e-14).all())
        a = published().iloc[0]
        self.assertAlmostEqual(a.H / a.K, 20, places=1)
        self.assertAlmostEqual(a.L, 0.0664135, places=6)

    def test_qr(self):
        rng = np.random.default_rng(123)
        X = rng.normal(size=(100, 14))
        # Include an exactly collinear nuisance term
        Z = rng.normal(size=(100, 6))
        Z[:, 1] = 2 * Z[:, 0]
        err = rng.uniform(0.3, 1.1, 100)
        R = reduce_design(X, Z, err)
        y = X @ np.arange(14)
        coef = np.linalg.lstsq(Z / err[:, None], y / err, rcond=None)[0]
        self.assertAlmostEqual(
            np.linalg.norm((y - Z @ coef) / err),
            np.linalg.norm(R @ np.arange(14)),
            places=10,
        )

    def test_geometry(self):
        self.assertAlmostEqual(THETA, 1.25186529, places=7)
        R = Rotation.random(20, random_state=1).as_matrix()
        d = np.load("solar_design.npz")
        X, _ = mats(d["4_0_base"], d["4_0_rv"], 5)
        for angle in [0.0, THETA, 10.0]:
            u = R @ basis(angle)
            np.testing.assert_allclose(tilt(u), angle, atol=1e-10)
            Y = u.reshape(len(R), 12) @ X.T
            u0, x = fit(Y, X, R @ basis(0), True)
            u1, y = fit(Y, X, u0.copy(), False)
            self.assertTrue((y <= x + 1e-12).all())
            np.testing.assert_allclose(tilt(u1), angle, atol=1e-5)

    def test_jacobian(self):
        rng = np.random.default_rng(101)
        X = rng.normal(size=(21, 12))
        R = Rotation.random(3, random_state=rng).as_matrix()
        for flat in [True, False]:
            U = R @ basis(0.0 if flat else THETA)
            J = jac(U, X, flat)
            for j in range(J.shape[1]):
                q = np.zeros(J.shape[:2])
                q[:, j] = 1.0e-6
                slope = (move(U, q, flat) - move(U, -q, flat)) / (2.0e-6)
                np.testing.assert_allclose(
                    slope.reshape(3, 12) @ X.T, J[:, j], atol=1e-8
                )

    def test_nested_and_paired(self):
        d = np.load("solar_design.npz")
        t = simulate(d["0_0_base"], d["0_0_rv"], 5, 134, n=32)
        self.assertTrue((t.near <= t.sep + 1e-8).all())
        self.assertTrue((t.filter(regex="_lr$") >= -1e-8).all().all())
        a = pd.read_csv("recovery.csv")
        self.assertEqual(len(a), 24)
        np.testing.assert_allclose(
            (a.tilt_p - a.flat_p) * a.n, a.gain - a.loss, atol=0.0001
        )
        self.assertLess(a[a["mode"] == "base"].nearmax.max(), 0.15)
        self.assertGreater(pd.read_csv("positive_control.csv").tilt_p.iloc[-1], 0.95)


if __name__ == "__main__":
    unittest.main()
