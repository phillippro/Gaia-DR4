import hashlib
import json
import unittest
from pathlib import Path

import numpy as np
from astropy.constants import au
from astropy.table import Table

from calibrate import intervals, simulate, tail
from inclination import upper_bound
from joint import IMAGE_JD, MASS_RATIO, Joint, mass, sky
from orbit import (CHEETHAM, GRID, INCL, OUTER, OUTER_POLE, PILOT, REFERENCE,
                   Search, coefficients, read_epoch)

ROOT = Path(__file__).resolve().parent
EPOCH = ROOT / "work" / "epoch.xml"


class GeometryTests(unittest.TestCase):
    def test_rv_is_line_of_sight_derivative(self):
        for orbit in (CHEETHAM, OUTER):
            jd = orbit.tp + np.array([0, .001, .37, -.21])*orbit.period
            dt = .001
            diff = orbit.coordinates(jd+dt) - orbit.coordinates(jd-dt)
            velocity = diff.imag * orbit.scale(1) * au.value/(2*dt*86400)
            np.testing.assert_allclose(velocity, orbit.rv(jd), rtol=1e-6, atol=1e-5)

    def test_outer_sign(self):
        # PA measured east from north. Reflex and relative positions are opposite.
        z = OUTER.coordinates(IMAGE_JD)
        rel = -sky(z*23.7, *OUTER_POLE)*np.sin(np.deg2rad(OUTER_POLE[0]))*23.8484
        np.testing.assert_allclose(abs(rel), [513, 535], atol=5)
        np.testing.assert_allclose(np.angle(rel, deg=True), [41.2, 41.3], atol=.2)
        self.assertGreater(OUTER.rv(2457937.)-OUTER.rv(2457936.), 0.)

    def test_mass_function(self):
        self.assertAlmostEqual(mass(CHEETHAM, 90, 1.05)*MASS_RATIO, 1.598, places=3)
        self.assertAlmostEqual(mass(PILOT, 6.5, 1.05), mass(PILOT, 173.5, 1.05), places=12)

    def test_profile_set_can_be_disjoint(self):
        d = np.full(len(INCL), 4.)
        d[2:4] = 0
        d[-1] = 2
        self.assertEqual(intervals(d), [[3., 3.5], [179.5, 179.5]])

    def test_monte_carlo_endpoints(self):
        self.assertEqual(tail(np.zeros(1000), 1.)["mc95"][0], 0.)
        self.assertGreater(tail(np.zeros(1000), 1.)["mc95"][1], 0.)
        self.assertEqual(tail(np.ones(1000), 1.)["mc95"][1], 1.)


class ProjectionTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(22)
        self.X = self.rng.normal(size=(33, 10))
        self.Z = self.rng.normal(size=(33, 4))
        A = self.rng.normal(size=(33, 8))
        self.cov = A @ A.T + np.eye(33)
        self.fit = Search(self.X, self.Z, self.cov)

    def test_projected_covariance(self):
        C = self.fit.compress
        np.testing.assert_allclose(C @ self.cov @ C.T, np.eye(4), atol=1e-12)
        np.testing.assert_allclose(C @ self.X, 0., atol=1e-12)

    def test_full_grid_vs_tree_and_direct_gls(self):
        L = np.linalg.cholesky(self.cov)
        A = np.linalg.solve(L, self.X)
        for y in self.rng.normal(size=(3, len(self.X))):
            info, delta, _ = self.fit.profile(y)
            g, i, o, penalty = self.fit.nearest(self.fit.compress @ y, 90)
            self.assertEqual((i, o), (info["i_deg"], info["node_deg"]))
            self.assertAlmostEqual(g, info["gain"], places=9)
            self.assertAlmostEqual(penalty, info["penalty_90"], places=9)
            for inc in (6.5, i, 90, 173.5):
                models = self.Z @ GRID[INCL == inc][0].T
                b = np.linalg.solve(L, y[:, None]-models)
                err = b - A @ np.linalg.lstsq(A, b, rcond=None)[0]
                exact = np.sum(err**2, axis=0).min()
                self.assertAlmostEqual(exact, info["null_chi2"]-g+delta[INCL == inc][0], places=8)

    def test_noiseless_recovery_at_both_poles(self):
        for i, o in [(6.5, 0), (33.5, 354), (90, 90), (146.5, 242), (173.5, 358)]:
            y = self.X @ np.arange(10) + self.Z @ coefficients(i, o)
            info, _, r = self.fit.profile(y)
            self.assertEqual((info["i_deg"], info["node_deg"]), (i, o))
            np.testing.assert_allclose(r, 0, atol=1e-11)

    def test_rank_failure(self):
        with self.assertRaises(ValueError):
            Search(self.X, self.X[:, :4], self.cov)


@unittest.skipUnless(EPOCH.is_file(), "Supply work/epoch.xml for observed-data tests")
class GaiaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = read_epoch(EPOCH)

    def test_reference_data(self):
        expected = json.loads((ROOT/"results/summary.json").read_text())["metadata"]
        self.assertEqual(hashlib.sha256(EPOCH.read_bytes()).hexdigest(), expected["sha256"])
        self.assertEqual(len(Table.read(EPOCH, format="votable")), 105)
        d = self.d
        self.assertEqual((d.counts.sum(), len(d.y), d.group.max()+1), (679, 77, 40))
        np.testing.assert_allclose(d.weights.sum(axis=1), 1)
        self.assertTrue(np.all(d.jd_tcb > d.jd_tdb))

    def test_pilot_and_shared_model(self):
        d = self.d
        table = np.loadtxt(ROOT/"results/profiles.tsv", skiprows=1)
        for j, (floor, shared, gain) in enumerate([(30, False, 14.788225988), (30, True, 11.66825545),
                                                  (60, False, 8.20713198), (100, False, 3.99905478)]):
            fit = Search(d.X, d.basis(), d.covariance(floor, shared))
            r, delta, _ = fit.profile(d.y)
            self.assertAlmostEqual(r["gain"], gain, places=6)
            np.testing.assert_allclose(table[:, j+1], delta, atol=1e-7)
            self.assertLess(upper_bound(fit, d.outer, 6.5, r["penalty_6p5"]), 1e-8)

    def test_simulation_replay(self):
        d = self.d
        cov = d.covariance(30, True)
        Z = d.basis()
        fit = Search(d.X, Z, cov)
        def trial():
            return simulate(fit, d, Z, cov, np.random.default_rng(2026), 12, 10)
        a, rows = trial()
        b, replay = trial()
        np.testing.assert_array_equal(a, b)
        self.assertEqual(rows, replay)

    def test_joint_synthetic_measurements(self):
        # No team velocities needed. Generate two exact Keplerians and arbitrary RV offsets.
        from dataclasses import replace
        t = np.linspace(2451400, 2461000, 100)
        v = PILOT.rv(t) + OUTER.rv(t)
        groups = {"a": np.c_[t[:40], v[:40]+51, np.ones(40)],
                  "b": np.c_[t[40:], v[40:]-184, np.ones(60)]}
        d = self.d
        p = np.array([PILOT.period, .390, PILOT.ecc, PILOT.omega, PILOT.k, 33.5, 354,
                      105, -1305, .38, 203.9, 346, *OUTER_POLE, 0, 0])
        y = d.basis(PILOT, legacy=False) @ coefficients(33.5, 354) + d.outer
        y += (23.8484 - REFERENCE[4])*d.X[:, 4]
        test = Joint(replace(d, y=y), groups, n_images=0)
        np.testing.assert_allclose(test.evaluate(p), 0., atol=1e-8)
        self.assertAlmostEqual(test.evaluate(p, True)["parallax_mas"], 23.8484, places=7)
        # The long-period parameterization must map back to the original
        # physical variables even when the period is held fixed.
        optimum, report = test.fit(33.5, 354, start=p, period_yr=105)
        self.assertAlmostEqual(report["C"]["period"], OUTER.period, places=6)
        self.assertAlmostEqual(optimum[9], OUTER.ecc, places=5)
        self.assertLess(report["objective"], 1e-7)


if __name__ == "__main__":
    unittest.main()
