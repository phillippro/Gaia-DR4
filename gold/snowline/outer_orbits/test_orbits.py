"""Numerical, physical, provenance and decision checks for the long-period follow-up."""
import tempfile
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from kepler_fit import (
    HD,
    Target,
    input_table,
    transform,
    physical,
    axis,
    kepler,
    orbital_xy,
    scan,
    compile_library,
    AU,
    TAU,
    DAYS,
    MJ,
    INPUT,
    OUT,
    HERE,
    JREF,
    prior,
)
from posterior import solve_mass, GM_SUN, derive, diagnostics
from forecast_rv import information, january, rv_orbit, linear_draws
from importance import systematic, mixture_draw


class Inputs(unittest.TestCase):
    def test_counts(self):
        a = input_table("stars")
        self.assertEqual(a.hd.tolist(), list(HD))
        self.assertEqual(a.hip_id.tolist(), [19428, 24205, 40687])
        self.assertEqual(a.gaia.tolist(), [83, 64, 84])
        self.assertEqual(a.hip_scans.tolist(), [76, 51, 149])
        self.assertLess(a.offset_arcsec.max(), 0.02)
        self.assertEqual(a.visits.sum(), 298)
        self.assertTrue((a.format_solution == 5).all())
        self.assertEqual(a.gaia_source_id.dtype.kind, "i")
        g = input_table("gaia")
        self.assertTrue(g.transit_id.is_unique)
        self.assertTrue((g.error > 0.0).all())
        self.assertLess(g.perspective.abs().max(), 0.001)

    def test_control(self):
        key = int(input_table("stars").set_index("hd").loc[33636, "gaia_source_id"])
        p = HERE.parent / "selection/inputs/dr4/target_epochs.parquet"
        a = pd.read_parquet(p, filters=[("source_id", "=", key)])
        b = input_table("gaia").query("hd==33636")
        for k in ["t", "psi", "pf", "y", "error", "transit_id"]:
            np.testing.assert_array_equal(a[k].to_numpy(), b[k].to_numpy())

    def test_hires(self):
        h = input_table("hires")
        d = input_table("hires_checks")
        self.assertEqual(len(h), 212)
        self.assertEqual(d.matched.sum(), 119)
        np.testing.assert_allclose(h.RV - h.CorV, h.RVcor, atol=0.00051)
        self.assertLess(abs(d.loc[d.hd != 26161, "slope"] - 1.0).max(), 0.01)
        for hd, n, extra in zip(HD, (156, 92, 71), (22, 1, 4)):
            a, b = [Target(hd, hires=x) for x in ("early", "full")]
            self.assertEqual(len(b.rv), n)
            self.assertEqual(len(b.rv) - len(a.rv), extra)
            self.assertLessEqual(max(a.rv[:, 0]), a.cut)
            self.assertTrue((b.rv[len(a.rv) :, 0] > a.cut).all())
            np.testing.assert_array_equal(a.rv, b.rv[: len(a.rv)])
            self.assertEqual(b.instruments, a.instruments)
            self.assertEqual(sum(b.rvtable.tel.isin(["j", "k"])), len(h[h.hd == hd]))
            self.assertLess(abs(b.rv[:, 1]).max(), 1000.0)


class Physics(unittest.TestCase):
    def test_velocity_sign(self):
        for hd in HD:
            t = Target(hd)
            p = physical(t.start[None, :])[0]
            for e in [0.0, p[1], 0.948]:
                p[1] = e
                times = np.linspace(p[3] - 0.4 * p[0], p[3] + 0.4 * p[0], 37)
                dt = 0.0005
                v = orbital_xy(times, p)[2]
                diff = (orbital_xy(times + dt, p)[1] - orbital_xy(times - dt, p)[1]) / (2.0 * dt)
                np.testing.assert_allclose(
                    v,
                    diff * axis(p) * AU * np.sqrt(1.0 - p[5] ** 2) / 86400.0,
                    rtol=1.0e-6,
                    atol=1.0e-5,
                )

    def test_axes(self):
        # An edge-on circular orbit at phase zero lies at the ascending node.
        for w in [0.0, np.pi / 2, 0.7]:
            p = np.array([1054.0, 0.0, 0.0, 0.0, 80.0, 0.0, w])
            kind = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [p[0] * 0.25, 0.0, 1.0]])
            np.testing.assert_allclose(
                scan(kind, p) / axis(p), [np.sin(w), np.cos(w), 0.0], atol=1.0e-12
            )

    def test_masses(self):
        m = np.geomspace(0.0002, 0.5, 100)
        primary = np.linspace(0.55, 1.50, 100)
        f = m ** 3 / (m + primary) ** 2
        np.testing.assert_allclose(solve_mass(f, primary), m, rtol=1.0e-10)
        p = physical(Target(33636).start[None, :])
        p[:, 5] = 0.0
        v = derive(p, np.ones(1))
        self.assertAlmostEqual(v["edge_on_mj"][0], v["mj"][0])
        self.assertAlmostEqual(v["mj"][0], 8.82, delta=0.12)

    def test_parameter_space(self):
        for hd in HD:
            t = Target(hd)
            z = t.start[None, :]
            p = physical(z)
            np.testing.assert_allclose(transform(p[:, : t.n]), z, atol=1.0e-12)
            lp = prior(hd, z, p)
            self.assertTrue(np.isfinite(lp).all())
            p[:, 5] = 1.0
            self.assertTrue(np.isneginf(prior(hd, z, p)).all())


class Numerical(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.TemporaryDirectory()
        cls.lib = compile_library(cls.folder.name)

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    def test_integrated_likelihood(self):
        rng = np.random.default_rng(79343)
        for hd in HD:
            for mode in ["joint", "gaia", "rv"]:
                t = Target(hd, self.lib, mode=mode, hires="full")
                x = np.tile(t.start, (14, 1))
                p = physical(x)
                p[:, 1] = np.r_[0.0, 0.988, rng.uniform(0, 0.96, 12)]
                p[:, 2] = rng.uniform(-4.0, 4.0, len(p))
                p[:, 5] = rng.uniform(-0.97, 0.97, len(p))
                p[:, 6] = rng.uniform(-3.0, 3.0, len(p))
                p[:, 7] *= np.exp(rng.normal(size=len(p)))
                p[:, 8:11] *= np.exp(rng.normal(size=(len(p), 3)))
                out = t.evaluate(p)
                ref = np.vstack([t.independent(v)[0] for v in p])
                np.testing.assert_allclose(out, ref, atol=4.0e-7, rtol=3.0e-8)

    def test_unknown_noisy_visit(self):
        x = Target(26161, self.lib, hires="full", extra=75.0)
        y = Target(26161, self.lib, hires="full")
        p = physical(x.start[None, :])
        a = x.evaluate(p)[0, 0]
        values = [y.evaluate(p)[0, 0]]
        for i in range(len(y.rv)):
            q = y.rv[i, 2]
            y.rv[i, 2] = q + 75.0 ** 2
            values.append(y.evaluate(p)[0, 0] - np.log(len(y.rv)))
            y.rv[i, 2] = q
        self.assertAlmostEqual(a, logsumexp(values) - np.log(2.0), places=6)

    def test_linears(self):
        t = Target(68988, self.lib, hires="full")
        p = physical(t.start[None, :])[0]
        q, diag = t.independent(p)
        U = diag[0][2]
        samples = linear_draws(t, np.tile(p, (4096, 1)), np.random.default_rng(112))
        normalized = np.linalg.solve(U, (samples - q[4:9]).T)
        np.testing.assert_allclose(normalized.mean(1), 0.0, atol=0.07)
        np.testing.assert_allclose(np.cov(normalized), np.eye(5), atol=0.09)

    def test_prediction(self):
        times = np.array([january(i) for i in [2027, 2028, 2032]])
        self.assertEqual(times[2] - times[0], 1826.0)
        for hd in HD:
            t = Target(hd, self.lib, hires="full")
            p = physical(t.start[None, :])
            r = orbital_xy(times, p[0])[2]
            if t.inner:
                r += orbital_xy(times, p[0, 11:])[2]
            np.testing.assert_allclose(rv_orbit(p, times)[0], r, rtol=1.0e-11)

    def test_expected_variance(self):
        a = np.linspace(-4.0, 4.0, 80)
        e = 0.5 + 0.06 * a
        v = a * 2.0
        self.assertAlmostEqual(information(e, 0.0 * v, 3.0)["fractional_sd_gain"], 0.0, places=9)
        weak = information(e, v, 12.0)
        nominal = information(e, v, 3.0)
        self.assertLess(weak["fractional_variance_gain"], nominal["fractional_variance_gain"])
        self.assertAlmostEqual(
            information(e, v + 100.0, 3.0)["mean_sd"], nominal["mean_sd"], places=9
        )
        # Direct integration of the discrete predictive mixture.
        y = np.linspace(-55.0, 55.0, 8193)
        sigma = np.sqrt(2.0) * 3.0
        q = np.exp(-0.5 * ((y[:, None] - v) / sigma) ** 2)
        means = (q @ e) / q.sum(1)
        truth = np.sum(q * (e - means[:, None]) ** 2) / q.sum()
        self.assertAlmostEqual(truth, nominal["rms_sd"] ** 2, delta=5.0e-6)

    def test_student_proposal(self):
        from scipy.stats import multivariate_t

        rng = np.random.default_rng(20)
        m = np.array([[-0.3, 0.2], [1.0, 0.5]])
        L = np.array([[[0.4, 0.0], [0.2, 0.9]], [[0.8, 0.0], [-0.1, 1.3]]])
        weights = np.array([0.3, 0.7])
        x, l = mixture_draw((weights, m, L), 3072, rng)
        log_ref = logsumexp(
            np.array(
                [
                    np.log(w) + multivariate_t.logpdf(x, z, S @ S.T, df=12)
                    for w, z, S in zip(weights, m, L)
                ]
            ),
            axis=0,
        )
        np.testing.assert_allclose(l, log_ref, atol=1.0e-10)
        counts = np.bincount(systematic(weights, 100, rng))
        np.testing.assert_array_equal(counts, [30, 70])


if __name__ == "__main__":
    unittest.main()
