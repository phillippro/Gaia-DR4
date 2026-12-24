"""Synthetic regression tests. No archive queries or team files required."""
import unittest
import numpy as np

from diagnostics import elements
from frame import MAS, tangent
from model import GM, MASS_RATIO
from predictive import orbit
from report import summary
from robustness import hip_loglike


def fixture():
    return np.array(
        [
            525.0,
            0.4,
            0.84,
            -0.9,
            90.0,
            0.6,
            -0.3,
            20.0,
            0.8,
            12.0,
            1.1,
            0.38,
            -0.5,
            60.0,
            1.0,
            *np.ones(9),
        ]
    )


class PosteriorTests(unittest.TestCase):
    def test_frame(self):
        east, north, pe, pn = tangent(359.99999, 30.0, 0.00001, 30.0, 5.0, -2.0)
        self.assertAlmostEqual(east, -np.deg2rad(0.00002) * MAS * np.cos(np.pi / 6), places=5)
        self.assertAlmostEqual(north, 0.0, places=4)
        self.assertAlmostEqual(pe, 5.0, places=5)
        self.assertAlmostEqual(pn, -2.0, places=5)

    def test_jacobi_state(self):
        # Restore the relative state at the reference epoch from derived elements.
        p = fixture()
        for vt in [-0.3, 0.3]:
            p[11] = vt
            e = elements(p[None, :])
            dt = 0.02
            xy, rv = orbit(e, "C", 2457589.5 + np.array([-dt, 0.0, dt]))
            self.assertAlmostEqual(abs(xy[0, 1] - p[7] * np.exp(1j * p[8])), 0.0, places=9)
            v = (xy[0, -1] - xy[0, 0]) * 365.25 / (2 * dt)
            self.assertAlmostEqual(abs(v - (p[10] + 1j * vt) * np.exp(1j * p[8])), 0.0, places=6)
            ratio = p[13] / (p[14] * MASS_RATIO + e["m_b"][0] + p[13])
            self.assertAlmostEqual(rv[0, 1], -p[12] * ratio * 4740.470463533348, places=7)

    def test_prior_volume(self):
        # Numerical change of variables to log-period, eccentricity and angular priors.
        p = fixture()

        def coords(q):
            d = elements(q)
            return np.column_stack(
                [
                    np.log(d["P_C"]),
                    d["e_C"],
                    np.cos(np.deg2rad(d["i_C"])),
                    np.deg2rad(d["M_C_2016"]),
                    np.deg2rad(d["omega_C"]),
                    np.deg2rad(d["node_C"]),
                ]
            )

        for depth in [12.0, 15.0]:
            p[9] = depth
            step = np.eye(24)[7:13] * 1e-5
            J = (coords(p + step) - coords(p - step)) / (2e-5)
            d = elements(p[None, :])
            mu = GM * (p[14] + (d["m_b"][0] + p[13]) / MASS_RATIO)
            expected = 3 * p[7] / ((mu * d["a_C"][0]) ** 1.5 * d["e_C"][0])
            np.testing.assert_allclose(abs(np.linalg.det(J)), expected, rtol=1e-7)

    def test_hip_correlations(self):
        r = np.array([[0.2, 2.0, 1.0, -1.0, 2.0]])
        diag = np.arange(1.0, 6.0)
        groups = np.array([1, 1, 3, 3, 3])
        for rho in [0.0, 0.5, 1.0]:
            v = np.diag(diag + 4 * (1 - rho)) + 4 * rho * np.equal.outer(groups, groups)
            expected = -0.5 * (np.linalg.slogdet(v)[1] + r[0] @ np.linalg.solve(v, r[0]))
            self.assertAlmostEqual(hip_loglike(r, diag, groups, np.array([2.0]), rho)[0], expected)

    def test_chain_disagreement(self):
        a = np.random.default_rng(73).standard_normal((4, 2500))
        self.assertLess(summary(a)["rhat"], 1.01)
        a[-1] *= 3
        self.assertGreater(summary(a)["rhat"], 1.05)


if __name__ == "__main__":
    unittest.main()
