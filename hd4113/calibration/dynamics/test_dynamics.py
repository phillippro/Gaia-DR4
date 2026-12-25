"""Deterministic public tests. No Gaia epoch files or team velocities required."""
import unittest
import numpy as np
from scipy.integrate import solve_ivp
from secular import GM, MJ, JD, C, parameters, integrate, field, scales
from orbits import barycentric, check_conversion, kepler, simulate, add_pn, masses
from diagnostics import elements
from fourth import fourth_parameters, integrate4, field4, check
from wide import initial, evolve
from imaging import sky, pa
from statistics_report import fraction, paired


def fixture(n=12):
    # Synthetic hierarchical orbits for convention and integration tests.
    p = np.zeros((n, 24))
    p[:, :15] = [
        420.0,
        0.1,
        0.84,
        1.1,
        54.0,
        0.71,
        -1.02,
        20.0,
        0.76,
        7.0,
        0.4,
        0.6,
        -0.9,
        40.0,
        1.05,
    ]
    rng = np.random.default_rng(791)
    p[:, 2] = rng.uniform(0.05, 0.91, n)
    p[:, 3] = rng.uniform(-3.0, 3.0, n)
    p[:, 5] = rng.uniform(-0.8, 0.8, n)
    p[:, 6] = rng.uniform(-3.0, 3.0, n)
    p[:, 8] = rng.uniform(-2.0, 2.0, n)
    p[:, 11] = rng.uniform(-0.95, 1.0, n)
    d = elements(p, JD)
    for name, val in {
        "parallax": 23.8,
        "pmra": 50.0,
        "pmdec": -113.0,
        "east": 20.0,
        "north": 22.0,
    }.items():
        d[name] = np.full(n, val)
    return d


class Dynamics(unittest.TestCase):
    def test_final_track_sample(self):
        # Some paths previously missed the last point by a rounding unit.
        p = fourth_parameters(fixture(80))[:16]
        for years in [-10000., 10000.]:
            r = integrate4(p, years=years, samples=5001)
            full = r["duration"] > abs(years) - 1.e-6
            self.assertTrue(full.any())
            self.assertTrue(np.all(r["samples"][full] == 5001))
            np.testing.assert_array_equal(r["track"][full, -1], r["final"][full])
            self.assertTrue(np.isfinite(r["track"][full]).all())
            self.assertTrue(np.isnan(r["track"][~full, -1]).all())

    def test_sign_and_state(self):
        check_conversion(fixture())
        d = fixture()
        xyz = barycentric(d, JD)
        self.assertLess(abs(np.einsum("ntij,ni->ntj", xyz, masses(d))).max(), 1.0e-12)
        rel = xyz[:, 0, 2, :2] - xyz[:, 0, 0, :2]
        np.testing.assert_allclose(
            sky(d, JD)[:, 0], rel[:, ::-1] * d["parallax"][:, None], atol=1.0e-10
        )
        np.testing.assert_allclose(pa(np.eye(2)), [90.0, 0.0])

    def test_specific_energy(self):
        d = fixture()
        for name in ("b", "C"):
            z = kepler(d, name, np.array([JD, JD + 3000.0, JD - 10000.0]))
            m = d["star"] + d["m_b"] / MJ + (d["m_C"] / MJ if name == "C" else 0.0)
            inv = 2 / np.linalg.norm(z[:, :, :3], axis=2) - np.sum(z[:, :, 3:] ** 2, axis=2) / (
                GM * m[:, None]
            )
            np.testing.assert_allclose(inv * d["a_" + name][:, None], 1.0, atol=1.0e-12)

    def test_quadrupole_limit(self):
        # Test particle, no GR, near circular, outer pole along z.
        i = 1.32
        e = 1.0e-4
        j = np.sqrt(1 - e * e)
        p = np.array(
            [
                [
                    0.0,
                    -j * np.sin(i),
                    j * np.cos(i),
                    e,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    1.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    4.0e4,
                    1.0,
                ]
            ]
        )
        r = integrate(p, years=2.0e6, qstop=0.001, tol=2.0e-12)
        self.assertAlmostEqual(r["emax"][0], np.sqrt(1 - 5.0 / 3 * np.cos(i) ** 2), places=7)
        self.assertGreater(r["t90"][0], 0.0)
        self.assertGreater(r["peaks"][0], 0.0)

    def test_quadrature(self):
        # Numerical two-anomaly integration of P2, P3 and P4 directly.
        check(fixture(18))

    def test_gradient(self):
        for v in parameters(fixture(5)):
            H, dy, g = field(v)
            num = [(field(v + x)[0] - field(v - x)[0]) / 2.0e-6 for x in np.eye(17)[:12] * 1.0e-6]
            np.testing.assert_allclose(num, g, atol=4.0e-8)
            self.assertLess(abs(dy @ g), 1.0e-10)
            self.assertLess(np.linalg.norm(dy[6:9] + v[14] * dy[:3]), 1.0e-11)

    def test_invariants_and_order(self):
        d = fixture()
        p = fourth_parameters(d)
        r = integrate4(p, years=-1.0e5, qstop=0.02, tol=1.0e-12)
        for k in ["max_constraint", "max_dH", "max_dL"]:
            self.assertLess(max(r[k]), 1.0e-8)
        p[:, 17] = 0
        a = integrate4(p, years=-1.0e5, qstop=0.02, tol=1.0e-12)
        b = integrate(p[:, :17], years=-1.0e5, qstop=0.02, tol=1.0e-12)
        np.testing.assert_allclose(a["final"], b["final"], atol=2.0e-10)

    def test_roundtrip(self):
        p = fourth_parameters(fixture(3))
        t = scales(p)["t_lk"].min() / 3
        x = integrate4(p, years=t, tol=1.0e-12)
        y = p.copy()
        y[:, :12] = x["final"]
        z = integrate4(y, years=-t, tol=1.0e-12)
        np.testing.assert_allclose(z["final"], p[:, :12], atol=1.0e-9)

    def test_dop853(self):
        p = fourth_parameters(fixture(1))
        t = -0.3 * p[0, 15]

        def rhs(time, state):
            return field4(np.r_[state, p[0, 12:]])[1]

        ref = solve_ivp(rhs, [0, -0.3], p[0, :12], rtol=1.0e-12, atol=1.0e-14, method="DOP853")
        val = integrate4(p, years=t, qstop=0.001, tol=1.0e-12)
        self.assertAlmostEqual(val["duration"][0], abs(t))
        np.testing.assert_allclose(val["final"][0], ref.y[:, -1], rtol=0.0, atol=2.0e-10)

    def test_stop(self):
        p = np.array(
            [
                [
                    0.0,
                    -0.8,
                    0.6,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    1.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    1.0e4,
                    1.0,
                ]
            ]
        )
        p[0, :3] *= np.sqrt(0.99)
        p[0, 3] = 0.1
        r = integrate(p, years=1.0e5, qstop=0.5, tol=1.0e-12, samples=1001)
        self.assertLess(r["duration"][0], 1.0e5)
        self.assertAlmostEqual(r["emax"][0], 0.5, places=9)
        self.assertTrue(np.isnan(r["track"][0, int(r["samples"][0]) :]).all())
        self.assertAlmostEqual(np.linalg.norm(r["final"][0, 3:6]), 0.5, places=8)
        with self.assertRaises(ArithmeticError):
            integrate(p, qstop=0.91)

    def test_rebound_pn(self):
        d = fixture(1)
        sim = simulate(d)
        sim.remove(index=2)
        add_pn(sim)
        o = sim.orbits()[0]
        n = 100
        sim.integrate(n * o.P)
        shift = np.angle(np.exp(1j * (sim.orbits()[0].omega - o.omega)))
        expected = (
            6
            * np.pi
            * n
            * GM
            * (d["star"][0] + d["m_b"][0] / MJ)
            / (d["a_b"][0] * C ** 2 * (1 - d["e_b"][0] ** 2))
        )
        self.assertAlmostEqual(shift / expected, 1.0, delta=0.003)

    def test_two_mass_cancellation(self):
        d = fixture(1)
        d["m_b"] = d["star"] * MJ
        p = fourth_parameters(d)
        self.assertEqual(p[0, 12], 0.0)

    def test_wide_limit_and_conservation(self):
        d = fixture(3)
        d["a_C"] = np.full(3, 38.0)
        d["e_C"] = np.full(3, 0.4)
        p, _ = initial(d, 0.0, 0.0)
        r = evolve(p, years=50000.0, tol=1.0e-12)
        self.assertLess(max(r["max_dL"]), 1.0e-10)
        self.assertLess(max(r["max_dH"]), 1.0e-8)
        p[:, 21] = 0.0
        a = evolve(p, years=50000.0, tol=1.0e-12)
        b = integrate4(p[:, :18], years=-50000.0, tol=1.0e-12)
        np.testing.assert_allclose(a["emin"], b["emin"], atol=1.0e-7)

    def test_apsidal_convention(self):
        from apsides import angle, labels

        t = np.linspace(0, 8 * np.pi, 501)
        # C's pole lies along z. The node is +x and b's transverse basis is z.
        omega = np.stack(
            [np.pi / 2 + 0.8 * np.sin(t), -np.pi / 2 + 0.8 * np.sin(t), t, t, t, t * 0]
        )
        x = np.zeros((*omega.shape, 12))
        x[:, :, 1] = -np.sqrt(0.75)
        x[:, :, 3] = 0.5 * np.cos(omega)
        x[:, :, 5] = 0.5 * np.sin(omega)
        x[:, :, 8] = 1.0
        w, e, sine = angle(x)
        np.testing.assert_allclose(np.exp(1j * w), np.exp(1j * omega), atol=1.0e-14)
        e[3, 123] = 0.0001
        ok = np.ones(len(w), bool)
        ok[4] = False
        self.assertEqual(list(labels(w, e, sine, ok)), [2, 3, 4, 1, 0, 5])

    def test_bulge_rates(self):
        from precession import parameters as bulge, field as bulge_field

        # Test against the independent closed apsidal rates, eqs 43-44.
        d = fixture(4)
        d["e_b"] = np.array([0.1, 0.65, 0.9, 0.975])
        for p in bulge(d, 10.0):
            H, dy, grad = bulge_field(p)
            _, plain, _ = field4(p[:18])
            j, e = p[:3], p[3:6]
            e2 = e @ e
            rate = p[18] * (1 + 1.5 * e2 + e2 ** 2 / 8) / (1 - e2) ** 5 + p[19] / (1 - e2) ** 2
            want = rate * np.cross(j / np.linalg.norm(j), e)
            np.testing.assert_allclose(dy[3:6] - plain[3:6], want, rtol=1e-10, atol=5e-13)
            np.testing.assert_allclose(dy[:3], plain[:3], atol=1e-13, rtol=0.0)
            fd = np.array(
                [
                    (bulge_field(p + x)[0] - bulge_field(p - x)[0]) / 2.0e-6
                    for x in np.eye(20)[:12] * 1.0e-6
                ]
            )
            np.testing.assert_allclose(grad, fd, atol=1.0e-8, rtol=1.0e-8)
            self.assertAlmostEqual(float(grad @ dy), 0.0, places=10)

    def test_bulge_control(self):
        from precession import parameters as bulge, integrate as propagate

        p = bulge(fixture(3), 10.0)
        p[:, 18:] = 0
        a = propagate(p, years=-1.0e5)
        b = integrate4(p[:, :18], years=-1.0e5)
        np.testing.assert_allclose(a["final"], b["final"], atol=1.0e-10, rtol=1.0e-10)
        self.assertLess(propagate(bulge(fixture(3), 10.0), years=-1.0e5)["max_dH"].max(), 1.0e-7)

    def test_prediction_contrast(self):
        from joint_prediction import contrast

        x = np.linspace(-1, 1, 101)
        q = contrast(np.column_stack((2 * x - 4, x)), 0.4, 0.15)
        self.assertAlmostEqual(q["mean_mas"], -4.0)
        self.assertAlmostEqual(q["slope_mas_deg"], 2.0)
        self.assertAlmostEqual(q["predictive_sd_mas"], 0.5)

    def test_position_angle_prediction(self):
        from imaging import probability_increase, TANGENT, XY, PRECISIONS

        x = probability_increase(XY[0] + np.array([-1.0, 1.0])[:, None] * TANGENT)
        for key in PRECISIONS:
            self.assertAlmostEqual(x[key], 0.5, places=11)
        y = probability_increase(XY[0][None, :] + TANGENT)
        self.assertAlmostEqual(y["1"], 0.84134474606854, places=11)
        self.assertGreater(y["0.2"], y["1"])
        self.assertLess(y["3"], y["1"])

    def test_index_matching(self):
        n = 24
        indices = np.arange(n)[::-1]
        r = dict(idx=indices, emin=indices / n)
        a = dict(idx=indices[::2], emin=indices[::2] / n)
        self.assertEqual(paired(r, a)["event"]["discordant"], 0.0)
        self.assertEqual(fraction(indices < 12, np.arange(n))["fraction"], 0.5)


if __name__ == "__main__":
    unittest.main()
