"""Tests with synthetic frames and the two published GRAVITY error ellipses."""
import unittest
from unittest.mock import patch
import numpy as np
from diagnostics import elements
from global_frame import basis, sky, solve, read_catalog
from gravity import JD, XY, DATES, arrays, covariance
from predictive import orbit
from report import solve_transposed
from test_posterior import fixture


class GravityTests(unittest.TestCase):
    def test_linear_draws(self):
        rng = np.random.default_rng(3391)
        A = rng.normal(size=(100, 11, 11))
        L = np.linalg.cholesky(A @ A.transpose(0, 2, 1) + np.eye(11))
        rhs = rng.normal(size=(100, 11))
        ref = np.linalg.solve(L.transpose(0, 2, 1), rhs[..., None])[..., 0]
        np.testing.assert_allclose(solve_transposed(L, rhs), ref, atol=1e-12)

    def test_large_identifiers(self):
        import tempfile
        from pathlib import Path

        ids = [5482551183847322496, 5482551183847322752]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "test.csv"
            path.write_text(
                "hip,source_id,x\n" + "".join(f"{i},{k},0.4\n" for i, k in enumerate(ids))
            )
            np.testing.assert_array_equal(read_catalog(path)["source_id"], ids)

    def test_epoch(self):
        p = fixture()
        e = elements(p[None, :], JD)
        xy, _ = orbit(e, "C", np.array([JD]))
        self.assertAlmostEqual(abs(xy[0, 0] - p[7] * np.exp(1j * p[8])), 0.0, places=10)
        self.assertAlmostEqual(
            float(e["M_C_2016"][0]),
            float(360 * (2457589.5 - e["Tp_C"][0]) / (365.25 * e["P_C"][0])),
            places=10,
        )

    def test_gravity_projection(self):
        dummy = (np.zeros((0, 16)), dict(applied=np.zeros(5)), None)
        with patch("gravity.data", return_value=dummy):
            rows, _, _ = arrays("local")
        self.assertEqual(rows.shape, (4, 16))
        for j, cov in enumerate(covariance()):
            r = rows[2 * j : 2 * j + 2]
            np.testing.assert_equal(r[:, 0], DATES[j])
            W = r[:, 5:7]
            np.testing.assert_allclose(W @ cov @ W.T, np.eye(2), atol=1e-12)
            np.testing.assert_allclose(np.linalg.solve(W, r[:, 2]), XY[j])
            residual = np.array([0.1, -0.12])
            self.assertAlmostEqual(
                np.sum((r[:, 2] - W @ (XY[j] - residual)) ** 2),
                residual @ np.linalg.solve(cov, residual),
                places=10,
            )

    def test_frame_rotation(self):
        rng = np.random.default_rng(31)
        a = rng.uniform(0, 360, 1000)
        b = np.degrees(np.arcsin(rng.uniform(-1, 1, len(a))))
        x, _ = basis(a, b, rng.uniform(6, 9.5, len(a)), rng.uniform(0, 1.6, len(a)))
        r, e, n = sky(a, b)
        rotation = np.array([-0.31, 0.74, 0.8])
        v = np.cross(rotation, r)
        truth = np.column_stack([(v * e).sum(1), (v * n).sum(1)])
        np.testing.assert_allclose(x[:, :, :3] @ rotation, truth, atol=1e-13)
        truth[::50] += 35
        fit = solve(x, truth, np.ones_like(truth))
        np.testing.assert_allclose(fit[:3], rotation, atol=0.005)

    def test_angles(self):
        pa = np.degrees(np.arctan2(*XY.T))
        np.testing.assert_allclose(pa, [38.606938, 38.580282], atol=1e-6)
        self.assertAlmostEqual(DATES[1] - DATES[0], 4.865, places=8)


if __name__ == "__main__":
    unittest.main()
