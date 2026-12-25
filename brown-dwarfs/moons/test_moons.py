"""Numerical checks with simulated inputs and optional checks of the real run."""
import unittest

import numpy as np
import pandas as pd
from scipy.stats import f

import g196
from catalog import sep
from epochs import EPOCH, NANOSECONDS, YEAR, af, aggregate, blocks, design, select
from fields import nearest
from followup import differential, matched
from physical import (
    capped_null,
    clipped,
    coefficients,
    injections,
    projected_size,
    semiaxis,
    wilson,
)
from scr1845 import frame
from search import (
    Scan,
    angular,
    dark_mass,
    null_design,
    orbit_xy,
    orientations,
    reflex,
    score,
    tail,
    wave,
)
from survey import draw


def mock(n=88):
    rng = np.random.default_rng(1)
    day = np.sort(rng.uniform(-900, 900, n)) + EPOCH
    theta = rng.uniform(0, 2 * np.pi, n)
    u = np.sin(theta)
    v = np.cos(theta)
    pf = (
        np.cos(2 * np.pi * (day - EPOCH) / YEAR) * u
        + 0.4 * np.sin(2 * np.pi * (day - EPOCH) / YEAR) * v
    )
    d = pd.DataFrame(
        dict(
            u=u,
            v=v,
            day=day,
            pf=pf,
            colour=rng.normal(size=n),
            sigma=rng.uniform(0.35, 1.0, n),
            multi=False,
        )
    )
    d["y"] = (
        design(d) @ np.array([0.4, 1.3, 15.0, -20.0, 42.0, 3.0, 0.98, -0.6])
        + rng.normal(size=n) * d.sigma
    )
    return d


def array(x):
    return "(" + ", ".join(map(str, x)) + ")"


class EpochTests(unittest.TestCase):
    def test_transit_average(self):
        r = dict(
            source_id="8489246913580246016",
            transit_id="3",
            blended="false",
            multipeak="false",
            used_by_agis_al=array(["true"] * 10),
            ra0="0",
            dec0="0",
            obs_time_tcb=array([2000 * NANOSECONDS] * 10),
            obs_time_bary_corr="86400000000",
            centroid_pos_error_al=array([1] * 10),
            centroid_pos_al=array([-10] + [5] * 8 + [100]),
            scan_pos_angle=array([90] * 10),
            parallax_factor_al="0.32",
            colour_factor_al=array([0.1] * 10),
        )
        a = aggregate(r)
        self.assertAlmostEqual(a["day"], 2000.001)
        self.assertEqual((a["n"], a["rejected"], a["source_id"]), (8, 1, r["source_id"]))
        np.testing.assert_allclose(
            [a["u"], a["v"], a["y"], a["sigma"]], [1, 0, 5, np.sqrt(0.125 + 0.04)], atol=1.0e-10
        )
        self.assertIsNone(aggregate(dict(r, blended="true")))
        with self.assertRaises(ValueError):
            af("(false, true)", True)

    def test_blocks_and_selection(self):
        np.testing.assert_array_equal(
            blocks(np.array([0.0, 7.0, 7.05, 15.0, 22.0, 35.0])), [0, 0, 0, 1, 1, 2]
        )
        d = mock()
        self.assertEqual(select(d, 2)[1], "single")
        self.assertEqual(select(d.assign(multi=True), 2)[1], "mixed")
        self.assertEqual(select(d.iloc[:12], 2)[1], "sparse")

    def test_match(self):
        d = mock()
        second = d.assign(day=d.day + 0.0001, y=0.7 * d.y)
        x, y = matched(d, second)
        self.assertEqual(len(x), len(d))
        self.assertEqual(len(nearest(d, second)[0]), len(d))
        self.assertRaises(ValueError, matched, d, pd.concat([second, second]))
        z, _ = differential(d, second)
        self.assertLess(np.max(np.abs(z.y - 0.3 * d.y)), 1e-4)
        self.assertAlmostEqual(sep(0.0001, 0, 359.9999, 0), 0.72, places=7)
        r = frame(252.0, -60.0)
        np.testing.assert_allclose(r @ r.T, np.eye(3), atol=1.0e-12)


class ScienceTests(unittest.TestCase):
    def test_reflex(self):
        for h in (13.0, 41.79, 70.0):
            for m in (0.003146, 0.5, 2.0, 9.0, 15.0, 1000.0):
                a = reflex(28.4, m, h, 39.6)
                self.assertAlmostEqual(dark_mass(28.4, a, h, 39.6), m, places=8)
        self.assertAlmostEqual(dark_mass(1.0, 0.0, 10.0, 20.0), 0.0)
        self.assertTrue(np.isnan(dark_mass(1.0, 0.1, np.nan, 2.0)))
        self.assertAlmostEqual(reflex(YEAR, 47.35, 1000.0, 100.0), 100 * 47.35 / 1047.35, places=9)

    def test_axes_and_orbits(self):
        a = orientations(np.random.default_rng(4), 3000).T
        np.testing.assert_allclose(angular(a), 1.0)
        b = np.random.default_rng(5).normal(size=(32, 4))
        np.testing.assert_allclose(semiaxis(b), angular(b), rtol=1e-12)
        np.testing.assert_allclose([projected_size(*r) for r in b], angular(b))
        x, z = orbit_xy(np.array([EPOCH + 4, EPOCH + 14]), 20.0, 0.7, 4.0)
        np.testing.assert_allclose([x, z], [[0.3, -1.7], [0, 0]], atol=1e-12)

    def test_tail(self):
        r = np.linspace(1.0e-6, 0.98, 80)
        for k in (2, 4):
            for dof in (12, 82):
                ref = -f.logsf(r / (1 - r) * (dof - k) / k, k, dof - k) / np.log(10)
                np.testing.assert_allclose(g196.statistic(r, dof, k), ref, atol=2e-13)
        self.assertEqual(tail(np.arange(9), 99), 0.1)
        self.assertEqual(tail(np.arange(9), 5), 0.5)
        self.assertLess(wilson(0, 512)[1], 0.008)
        self.assertAlmostEqual(wilson(5, 10)[0], 0.23659309)

    def test_weighted_search(self):
        d = mock()
        x = null_design(d, 1, (1550.0, 0.25, 42.0))
        s = Scan(d, x, low=20.0, high=300.0)
        y = d.y.to_numpy() / s.sigma
        for i in (0, 1, 20, s.stat.argmax()):
            r = s.fixed(s.period[i])
            b = np.column_stack([x, wave(d, s.period[i])]) / s.sigma[:, None]
            coeff = np.linalg.lstsq(b, y, rcond=None)[0]
            v = y - b @ coeff
            np.testing.assert_allclose(s.coeff[i], coeff[-4:], rtol=1e-8)
            self.assertAlmostEqual(r["alpha_mas"], s.alpha[i], places=8)
            self.assertAlmostEqual(s.gain[i], s.chi - v @ v, places=8)
        np.testing.assert_allclose(s.resid(s.w), 0.0, atol=1.0e-11)
        with self.assertRaises(ValueError):
            Scan(d, np.column_stack([x, x[:, 1]]))

    def test_injected_orbit(self):
        d = mock()
        p = 82.267
        d["y"] += 6 * wave(d, p) @ orientations(np.random.default_rng(2), 1)[:, 0]
        s = Scan(d, design(d), low=4.0)
        peak = s.refine(s.stat.argmax())
        self.assertLess(abs(1 / p - 1 / peak["day"]), 0.05 / s.span)
        self.assertLess(abs(peak["alpha_mas"] - 6.0), 0.5)
        self.assertLess(abs(peak["parallax_fit"] - 42.0), 0.6)

    def test_injection_and_cap_against_direct_fits(self):
        d = mock(43)
        s = Scan(d, design(d), low=40.0, high=300.0)
        inv = coefficients(s)
        limits = reflex(s.period, 6.0, 50.0, 50.0)
        rng = np.random.default_rng(14)
        orient = orientations(rng, 7)
        amps = np.array([0.01, 0.5, 4.0])
        noise = s.noise(rng, 7, "wild")
        for p in (99.0, 300.0):
            (u, c), (pu, pc) = injections(s, p, amps, noise, orient, chunk=3, cap=(inv, limits))
            ref, pref = injections(s, p, amps, noise, orient, chunk=3)
            np.testing.assert_allclose(u, ref, atol=5.0e-5)
            np.testing.assert_allclose(pu, pref)
            for j, a in enumerate(amps):
                z = noise + a * (wave(d, p) @ orient) / s.sigma[:, None]
                val, period = s.maxima(z, with_periods=True)
                np.testing.assert_allclose(u[j], val, atol=6e-5)
                np.testing.assert_allclose(pu[j], period)
                np.testing.assert_allclose(c[j], capped_null(s, inv, limits, z), atol=6e-5)
                alt = Scan(d.assign(y=z[:, 0] * s.sigma), design(d), low=40.0, high=300.0)
                g = clipped(alt.gain, alt.alpha, limits)
                self.assertAlmostEqual(pc[j, 0], alt.period[g.argmax()])
                self.assertAlmostEqual(c[j, 0], score(g.max() / alt.chi, s.df0), places=4)
        self.assertTrue(np.all(c <= u + 1.0e-6))

    def test_block_signs(self):
        s = Scan(mock(44), design(mock(44)), build=False)
        group = (47, np.arange(44) // 2, 22)
        u = draw(s, "1200000000000000123", group, "wild", 100)
        v = draw(s, "1200000000000000133", group, "wild", 100)
        np.testing.assert_array_equal(u, v)
        signs = u * np.sqrt(1 - s.h[:, None]) / s.z[:, None]
        np.testing.assert_allclose(np.abs(signs), 1.0)
        np.testing.assert_allclose(signs[::2], signs[1::2])
        self.assertGreater(np.std(np.mean(signs, axis=0)), 0.1)

    def test_g196_operator(self):
        d = mock()
        s = Scan(d, design(d), build=False)
        steps = np.array([222.0, 228.46, 233.88])
        _, _, east, size, stats = g196.fits(s, steps, 4)
        ref = s.fixed(228.46)
        np.testing.assert_allclose(
            [size[1], stats[1], east[1]],
            [ref["alpha_mas"], ref["score"], np.hypot(ref["cos_E"], ref["sin_E"])],
        )


class AdditionalChecks(unittest.TestCase):
    def test_model_choice(self):
        from family import paired

        trial = np.arange(9, dtype=float)
        p, adj, mx = paired([7.5, 7.5], np.stack([trial, trial]))
        np.testing.assert_allclose([p, adj, mx], np.full((3, 2), 0.2))
        p, adj, mx = paired([7.5, 7.5], np.stack([trial, trial[::-1]]))
        np.testing.assert_allclose(p, 0.2)
        np.testing.assert_allclose([adj, mx], 0.3)
        p, adj, mx = paired([7, 7], np.stack([trial, trial]))
        np.testing.assert_allclose([p, adj, mx], 0.3)

    def test_velocity_geometry(self):
        from velocities import KM_PER_AU_DAY, line_of_sight, velocity

        coeff = orientations(np.random.default_rng(72), 24).T
        times = np.array([-90.0, 0.0, 10.0, 50.0])
        period, plx = 80.0, 50.0
        for c in coeff:
            z = line_of_sight(c)
            mat = np.vstack((c.reshape(2, 2), z))
            np.testing.assert_allclose(mat.T @ mat, np.eye(2), atol=1e-13)

            def distance(t):
                phase = 2 * np.pi * t / period
                return z @ np.stack([np.cos(phase), np.sin(phase)]) / plx

            val, k = velocity(c, period, plx, times)
            finite = (distance(times + 1e-5) - distance(times - 1e-5)) * KM_PER_AU_DAY / 2e-5
            np.testing.assert_allclose(val, finite, atol=1e-8)
            self.assertLessEqual(np.max(abs(val)), k)
        self.assertEqual(velocity(np.eye(2), period, plx, times)[1], 0.0)
        pattern, k = velocity([[1.0, 0.0], [0.0, 0.0]], period, plx, np.array([0.0, 20.0, 40.0]))
        np.testing.assert_allclose(pattern, [k, 0.0, -k], atol=1e-10)

    def test_keck_likelihood(self):
        from velocities import contrast, obs, rv_evidence

        rv = pd.DataFrame(
            {
                "hjd_minus_2400000": [56800.0, 56817.0, 56904.0],
                "rv_kms": [-13.0, -12.0, -10.0],
                "plus_kms": [0.9, 0.8, 0.65],
                "minus_kms": [0.8, 1.0, 0.7],
            }
        )
        p = np.array([82.3, 82.3])
        amp = np.array([0.0, 2.0])
        ph = np.array([0.11, 0.66])
        ratio, quiet = rv_evidence(rv, p, amp, ph, 0.4, 0.5)
        t, v, e = obs(rv, 0.4, 0.5)
        mean, r = contrast(v, e)
        self.assertAlmostEqual(ratio[0], 1.0)
        self.assertAlmostEqual(quiet[0], 1 - np.exp(-0.5 * r @ r))
        fit = amp[1] * np.cos(2 * np.pi * t / p[1] + ph[1])
        lr = []
        for sign in (1, -1):
            delta = v - sign * fit
            gamma = np.sum(delta / e ** 2) / np.sum(e ** -2)
            lr.append(np.exp((r @ r - np.sum(((delta - gamma) / e) ** 2)) / 2))
        self.assertAlmostEqual(np.mean(lr), ratio[1])
        rv["rv_kms"] += 204.0
        np.testing.assert_allclose(rv_evidence(rv, p, amp, ph, 0.4, 0.5), [ratio, quiet])
        self.assertLess(quiet[1], quiet[0])

    def test_keck_projection(self):
        from velocities import N_FREQ, likelihood_grid, sufficient, velocity

        d = mock()
        s = Scan(d, design(d), build=False)
        grid = sufficient(s, 82.3)
        points = np.random.default_rng(544).uniform(size=(40, 5))
        weights, p, m, k, phi = likelihood_grid(grid, points, 40.0, 45.0)
        vals = []
        for i, r in enumerate(points):
            self.assertEqual(p[i], grid[0][int(r[0] * N_FREQ)])
            c = 2 * r[2] - 1
            node = 2 * np.pi * r[4]
            rotate = lambda x: np.array([[np.cos(x), -np.sin(x)], [np.sin(x), np.cos(x)]])
            coeff = (rotate(node) @ np.diag([1.0, c]) @ rotate(phi[i])).ravel() * reflex(
                p[i], m[i], 40.0, 45.0
            )
            orbit = wave(d, p[i]) @ coeff
            fit = np.linalg.lstsq(s.w, (d.y.to_numpy() - orbit) / s.sigma, rcond=None)[0]
            residual = (d.y.to_numpy() - orbit) / s.sigma - s.w @ fit
            vals.append((s.chi - residual @ residual) / 2)
            speed, scale = velocity(coeff, p[i], 45.0, s.t)
            self.assertAlmostEqual(scale, k[i])
            ref = k[i] * np.cos(2 * np.pi * s.t / p[i] + phi[i])
            np.testing.assert_allclose(speed, ref if speed @ ref > 0 else -ref, atol=1e-10)
        np.testing.assert_allclose(weights, np.exp(np.array(vals) - max(vals)), rtol=1e-8)

    def test_projection_and_elliptical_speed(self):
        from harmonics import geometry, project, velocity_at
        from velocities import KM_PER_AU_DAY, line_of_sight, velocity

        p = 163.92
        t = np.array([-490.0, 22.0, 88.0, 119.47])
        for size, c, node, phi in [
            (1.4, 0.7, 1.1, 3.1),
            (0.9, -0.44, 3.1, 5.2),
            (0.54, 0.0, 0.7, -2.5),
        ]:
            m = project(size, c, node, phi)
            np.testing.assert_allclose(project(*geometry(m)), m, atol=1.0e-12)
            np.testing.assert_allclose(
                velocity_at(t, p, 0.0, 0.0, m, 22.0), velocity(m, p, 22.0, t)[0], atol=1.0e-12
            )
            z = line_of_sight(m)

            def los(dt):
                return z @ np.array(orbit_xy(dt + EPOCH, p, 0.64, 12.4)) / 22.0

            finite = KM_PER_AU_DAY * (los(t + 0.0001) - los(t - 0.0001)) / 0.0002
            np.testing.assert_allclose(velocity_at(t, p, 0.64, 12.4, m, 22.0), finite, atol=1.0e-7)

    def test_synthetic_flux(self):
        from photometry import periodic

        d = mock()
        f = 0.036 * np.sin(2 * np.pi * (d.day.to_numpy() - EPOCH) / 262.0)
        a, p, tail = periodic(d, f, np.ones(len(d)), 262.0, 999, 42)
        self.assertAlmostEqual(a, 0.036)
        self.assertAlmostEqual(p, 1.0)
        self.assertLess(tail, 0.01)

    def test_reference_median(self):
        from references import subtract

        d = mock()
        a = np.ones((16, len(d)))
        a[3] = 100
        a[:12, 0] = np.nan
        z, keep = subtract(d, a)
        self.assertEqual(len(z), len(d) - 1)
        self.assertFalse(keep[0])
        np.testing.assert_allclose(z.y.to_numpy(), d.y.to_numpy()[1:] - 1)
        np.testing.assert_allclose(z.sigma.to_numpy(), d.sigma.to_numpy()[1:])

    def test_orbit_gradient(self):
        from harmonics import likelihood

        d = mock()
        s = Scan(d, design(d), build=False)
        for z in [
            np.array([0.33, 0.66, -0.4, 0.9, -0.1]),
            np.array([-0.2, 0.9, 0.14, 2.0, 0.33, 0.87, 1.31]),
        ]:
            chi, grad = likelihood(z, s, 164.5, 45.0, 32.0)

            def numeric(j):
                dz = np.eye(len(z))[j] * 1.0e-6
                return (
                    likelihood(z + dz, s, 164.5, 45.0, 32.0)[0]
                    - likelihood(z - dz, s, 164.5, 45.0, 32.0)[0]
                ) / 2.0e-6

            np.testing.assert_allclose(
                grad, [numeric(j) for j in range(len(z))], rtol=1.0e-6, atol=3.0e-7
            )

    def test_large_phase_kepler(self):
        from modes import kepler

        rng = np.random.default_rng(8832)
        f = np.r_[rng.uniform(-np.pi, np.pi, 2048), 0.0, 1.0e-10, -1.0e-10, np.pi, -np.pi]
        for e in [0.0, 0.13, 0.74, 0.9]:
            c, h = kepler(f, e)
            np.testing.assert_allclose(c * c + h * h, 1.0, atol=1.0e-14)
            np.testing.assert_allclose(
                np.angle(np.exp(1j * (np.arctan2(h, c) - e * h - f))), 0.0, atol=1.0e-12
            )

    def test_global_projection(self):
        from harmonics import project, velocity_at
        from modes import physical_draws

        rng = np.random.default_rng(145)
        d = mock()
        s = Scan(d, design(d), build=False)
        host, plx = 41.0, 32.0
        z = rng.uniform(size=(27, 7))
        day = np.array([17.983, -40.0, 303.0])
        p = np.geomspace(2.0, 300.0, len(z))
        for eccentric in [False, True]:
            mass, e, sky, rv = physical_draws(
                z, 99.0, s, host, plx, eccentric, day, frequency=1 / p
            )
            for j, r in enumerate(z):
                mat = project(
                    reflex(p[j], mass[j], host, plx),
                    2 * r[2] - 1,
                    2 * np.pi * r[4],
                    2 * np.pi * r[3],
                )
                periastron = p[j] * r[6] if eccentric else 0.0
                ref = wave(d, p[j], e[j], periastron) @ mat.ravel()
                np.testing.assert_allclose(ref, sky[j], atol=1.0e-10)
                prediction = velocity_at(day, p[j], e[j], periastron, mat, plx)
                np.testing.assert_allclose(
                    prediction, np.sign(prediction @ rv[j]) * rv[j], atol=2.0e-9
                )

    def test_marginal_comparison(self):
        from types import SimpleNamespace

        from family import MODELS
        from integrated import draws, summarize

        d = mock()
        s = Scan(d, design(d), build=False)
        scans = {m: s for m in MODELS}
        v = pd.DataFrame(
            dict(
                hjd_minus_2400000=[57230.0, 57833.0, 57980.0],
                rv_kms=[11.6, 12.7, 11.5],
                plus_kms=[0.5, 0.6, 0.3],
                minus_kms=[0.4, 0.55, 0.3],
            )
        )
        target = SimpleNamespace(mass_for_sim_mj=41.0, parallax_mas=30.0)
        rng = np.random.default_rng(42)
        z = rng.uniform(size=(60, 7))
        z[:, 5:] = 0.0
        c, p = draws(z[:, :5], scans, target, v, 82.0)
        ecc, q = draws(z, scans, target, v, 82.0, True)
        self.assertAlmostEqual(p, q)
        np.testing.assert_allclose(c, ecc[:, :-1], rtol=1.0e-9, atol=1.0e-11)
        for data, flag in [(c, False), (ecc, True)]:
            data[:, 4:13] = 1.0
            for r in summarize(data, flag):
                self.assertAlmostEqual(r["astrometry_ratio"], 1.0)
                self.assertAlmostEqual(r["joint_ratio"], 1.0)
                self.assertAlmostEqual(r["relative_rv"], 1.0)

    def test_nearby_wrap_and_contaminants(self):
        from nearby import pair_screen

        base = dict(
            parallax=40.0,
            parallax_error=0.01,
            pmra=101.0,
            pmdec=-90.0,
            pmra_error=0.1,
            pmdec_error=0.1,
            phot_g_mean_mag=12.0,
            phot_rp_mean_mag=11.0,
            dec=0.0,
            ruwe=1.1,
            ipd_frac_multi_peak=0,
            visibility_periods_used=33,
            astrometric_n_good_obs_al=456,
            teff=3000.0,
        )
        df = pd.DataFrame(
            [
                dict(base, source_id=str(i + 1), ra=ra)
                for i, ra in enumerate([359.999, 0.0, 0.001, 0.002, 0.003, 0.2, 0.02])
            ]
        )
        df.loc[0, ["phot_g_mean_mag", "phot_rp_mean_mag"]] = [20.0, 18.0]
        df.loc[2, "parallax"] = 34.0
        df.loc[3, "pmra"] = -110.0
        df.loc[4, ["phot_g_mean_mag", "phot_rp_mean_mag"]] = [19.0, 18.5]
        df.loc[4, "pmra"] = 900.0
        pairs, n = pair_screen(df, {"1": "test"})
        self.assertEqual(n, 1)
        self.assertEqual(pairs.companion_id.tolist(), ["2", "7"])
        self.assertEqual(pairs.primary_choice.tolist(), [True, False])
        self.assertTrue((pairs.status == "survey").all())
        self.assertAlmostEqual(pairs.projected_au.iloc[0], 90.0, places=4)

    def test_correlated_projection(self):
        from correlation import block_fit, gains

        d = mock(63)
        d["day"] = np.sort(np.tile(d.day.to_numpy()[:21], 3) + np.repeat([0.0, 0.15, 1.0], 21))
        s = Scan(d, design(d), build=False)
        orbit = np.random.default_rng(488).normal(size=(19, len(d)))
        for gap, rho in [(0.25, 0.4), (7.0, 0.8), (7.0, 0.0)]:
            m = block_fit(s, 82.0, gap, rho)
            group = blocks(s.t, gap)
            r = np.eye(len(d)) * (1.0 - rho) + rho * (group[:, None] == group[None, :])
            w = np.linalg.inv(np.linalg.cholesky(r))
            x = w @ s.w
            y = w @ (d.y.to_numpy() / s.sigma)

            def msq(a):
                res = a - x @ np.linalg.lstsq(x, a, rcond=None)[0]
                return np.sum(res ** 2, axis=0)

            actual = msq(y)
            self.assertAlmostEqual(m.chi, actual)
            np.testing.assert_allclose(
                gains(orbit, [m])[0], actual - msq(y[:, None] - w @ orbit.T), atol=1.0e-9
            )
            logdet = np.linalg.slogdet(r)[1] + np.linalg.slogdet(x.T @ x)[1]
            np.testing.assert_allclose(
                m.log_null, -0.5 * (logdet + np.array([actual, s.df0 * np.log(actual)]))
            )
            a = np.column_stack([x, w @ (wave(d, 82.0) / s.sigma[:, None])])
            b = np.linalg.lstsq(a, y, rcond=None)[0]
            self.assertAlmostEqual(m.alpha, angular(b[-4:])[0])
            self.assertAlmostEqual(m.gain, actual - np.sum((y - a @ b) ** 2))

    def test_white_limit(self):
        from types import SimpleNamespace

        from correlation import block_fit, trials
        from family import MODELS
        from integrated import draws, summarize

        d = mock()
        s = Scan(d, design(d), build=False)
        rv = pd.DataFrame(
            dict(
                hjd_minus_2400000=[57123.0, 58117.0, 58348.0],
                rv_kms=[11.6, 12.7, 11.5],
                plus_kms=[0.5, 0.6, 0.3],
                minus_kms=[0.4, 0.55, 0.3],
            )
        )
        t = SimpleNamespace(mass_for_sim_mj=40.0, parallax_mas=32.0)
        z = np.random.default_rng(1).uniform(size=(511, 5))
        d, _ = draws(z, {name: s for name in MODELS}, t, rv, 82.0)
        initial = summarize(d)[:4]
        result, near, ess = trials(z, t, s, [block_fit(s, 82.0, 0.0, 0.0)], rv, 82.0)
        for i, (v, u, n) in enumerate(zip(result.ravel(), near.ravel(), ess.ravel())):
            self.assertAlmostEqual(initial[i]["joint_ratio"], v)
            self.assertAlmostEqual(initial[i]["local_fraction"], u / v)
            self.assertAlmostEqual(initial[i]["ess"], n)

    def test_proposal_density(self):
        from correlation import sampler

        edge = np.array([0.0, 0.01, 0.5, 2.0, 4.0])
        select = sampler(edge, np.array([0.3, 0.25, 0.15, 0.30]))
        v, w = select((np.arange(10000) + 0.5) / 10000)
        self.assertTrue(np.all(np.diff(v) > 0))
        self.assertTrue(np.all(w > 0))
        self.assertAlmostEqual(w.mean(), 1.0)
        self.assertAlmostEqual(w @ v / len(w), 2.0)
        self.assertAlmostEqual((w * v) @ v / len(w), 16 / 3, places=6)

    def test_temperature_screen(self):
        from cool import disposition, make_batches

        d = pd.DataFrame(
            dict(
                source_id=["1", "2", "3"],
                ra=[33.0, 14.0, 34.0],
                flags_espucd=[0, 3, 2],
                parallax=[20.0, 20.0, 20.0],
                parallax_error=[0.1, 0.1, 5.0],
                speed=[45.0, 45.0, 45.0],
                mg=[17.0, 17.0, 17.0],
                unreliable_astrometry=[False, False, False],
                companion_id=["2", "1", "2"],
            )
        )
        self.assertEqual(list(disposition(d)), ["selected", "lower XP quality", "parallax"])
        self.assertEqual(make_batches(d), {"epoch_xp0": ["1", "2"], "epoch_xp1": ["3"]})


class ExtendedPhysics(unittest.TestCase):
    def test_acceleration_and_ceiling(self):
        from long_physics import HOST, wide_accel

        # At 1 AU, 1 solar mass has an inverse dynamical time of 2*pi/yr.
        self.assertAlmostEqual(wide_accel(0.03, 30.0), (2 * np.pi) ** 2 * 30.0)
        self.assertAlmostEqual(wide_accel(0.06, 30.0, 2.0), wide_accel(0.03, 30.0) / 2.0)
        for day in (30.0, 300.0, 1100.0):
            alpha = reflex(day, 13.0, HOST, 60.0)
            mass = np.geomspace(0.1, 1000, 301)
            smaller = reflex(day, np.minimum(13.0, 0.3 * mass), mass, 60.0)
            self.assertTrue((smaller < alpha).all())

    def test_correlated_long_fit(self):
        from long_physics import evaluate, setup

        d = mock()
        for fixed, k in [(True, 1), (True, 2), (False, 1)]:
            s = setup(d, 42.0, order=k, fixed=fixed, scan=True, rho=0.6)
            labels = blocks(d.day.to_numpy())
            c = (0.4 * np.eye(len(d)) + 0.6 * (labels[None, :] == labels[:, None])) * np.outer(
                d.sigma, d.sigma
            )
            L = np.linalg.cholesky(c)
            x = np.linalg.solve(L, s.x)
            y = np.linalg.solve(L, s.y)
            b = np.linalg.lstsq(x, y, rcond=None)[0]
            np.testing.assert_allclose(s.chi2, np.sum((y - x @ b) ** 2), rtol=1.0e-10)
            for size in (5, 7):
                point = np.array([2.17, 0.89, -0.21, 1.7, 2.9, 0.62, 1.49])[:size]
                h = 1.0e-6 * np.eye(size)
                v, grad = evaluate(s, point)
                fd = np.array(
                    [(evaluate(s, point + r)[0] - evaluate(s, point - r)[0]) / 2.0e-6 for r in h]
                )
                np.testing.assert_allclose(grad, fd, rtol=2.0e-6, atol=1.0e-4)
                out = evaluate(s, point, True)
                self.assertAlmostEqual(2 * v, out["chi2"], places=8)
                self.assertAlmostEqual(out["axis_ratio"], point[1])
                coeff = np.array([out[col] for col in ("A", "F", "B", "G")])
                ephem = wave(d, out["day"], out["ecc"], out["peri_days"])
                r = y - np.linalg.solve(L, ephem @ coeff)
                u = r - x @ np.linalg.lstsq(x, r, rcond=None)[0]
                np.testing.assert_allclose(u @ u, 2 * v, rtol=1.0e-9)

    def test_matched_orbit_projection(self):
        from paired_astrometry import joint, matrix

        a = mock(77).assign(transit_id=[str(k) for k in range(77)])
        b = a.iloc[2:-4].copy().reset_index(drop=True)
        b["y"] += np.sin(2.1 * b.day)
        b["sigma"] *= 0.61
        b["day"] += 4.0e-5
        e = (70.0, 0.27, 2.0)
        orbit = wave(a, 56.7)
        for rho in [0.0, 0.4]:
            s, n = joint(a, b, 2, e, False, rho)
            self.assertEqual(n, len(b))
            # Independent fit to the untransformed pair with a dense covariance.
            err = np.r_[a.sigma, b.sigma]
            inv = np.eye(len(err))
            i = np.arange(n) + 2
            j = np.arange(n) + len(a)
            inv[i, j] = inv[j, i] = rho
            L = np.linalg.cholesky(inv * np.outer(err, err))
            h = matrix(a, b, 2, e)
            X = np.column_stack([h, np.vstack([orbit, np.zeros((n, 4))])])
            wx = np.linalg.solve(L, X)
            wy = np.linalg.solve(L, np.r_[a.y, b.y])
            beta = np.linalg.lstsq(wx, wy, rcond=None)[0]
            f = s.fixed(56.7)
            np.testing.assert_allclose(
                s.chi - f["gain"], np.sum((wy - wx @ beta) ** 2), rtol=1.0e-10
            )
            np.testing.assert_allclose(
                beta[-4:], [f[k] for k in ("cos_E", "sin_E", "cos_N", "sin_N")], atol=1.0e-9
            )
            self.assertAlmostEqual(f["parallax_fit"], beta[4], places=8)

    def test_cd_rv_scale(self):
        from paired_astrometry import (
            EPOCH_JD,
            JD0,
            LB,
            TDB0,
            cd_template,
            conditional_cd,
            periastron,
        )

        d = mock(35)
        orbit = periastron(2457961.53520, 20.897782, 0.309, np.deg2rad(-0.1))
        tcb = JD0 + (2457961.53520 - JD0 - TDB0 / 86400.0) / (1 - LB)
        x, y = orbit_xy(np.array([tcb - EPOCH_JD + EPOCH]), *orbit)
        self.assertAlmostEqual(np.rad2deg(np.arctan2(y, x))[0], -0.1, places=6)
        p, a, model = cd_template(Scan(d, design(d), build=False), 44.654)
        self.assertAlmostEqual(p, 171.496595)
        self.assertAlmostEqual(a, 0.22394, places=5)
        self.assertEqual(model.shape, (35, 2))
        # With an unobservable projected signal, the separate-scale odds are unity.
        res = conditional_cd(d, mock(), 0.0, 1, n_quad=32, angle_count=32)
        self.assertAlmostEqual(res["separate_ratio"], 1.0, places=11)

    def test_continuum_bound(self):
        from optimal_search import continuum_bound

        d = mock(90)
        # Force a strong 0.88-day circular orbit, then bracket the whole interval.
        d = d.assign(y=wave(d, 0.88) @ np.array([0.38, 0.06, 0.05, 0.26]) + 0.20 * d.y.to_numpy())
        s = Scan(d, design(d), build=False)
        axis = 0.46
        upper, split, cells = continuum_bound(s, axis, oversample=8)
        self.assertGreater(cells, 0)
        self.assertGreater(split, 0)
        self.assertGreaterEqual(upper + 1.0e-7, s.fixed(0.88)["gain"])
        # Check many off-grid periods, both orientations and the high-frequency tail.
        rng = np.random.default_rng(713)
        for period in [split, 1.0, 0.88, *rng.uniform(0.005, 1.0, 60)]:
            x = (
                wave(d, period)
                @ (orientations(rng, 32) * (axis * period ** (2.0 / 3)))
                / s.sigma[:, None]
            )
            z = s.resid(x)
            gains = 2 * s.z @ z - (z * z).sum(axis=0)
            self.assertLessEqual(gains.max(), upper + 1.0e-8)

    def test_operator_norm_projection(self):
        from orbit_limit import project

        rng = np.random.default_rng(852)
        for c in [np.zeros((2, 2)), np.eye(2), np.diag([1.0, -1.0]), *rng.normal(size=(24, 2, 2))]:
            u, sv, v = np.linalg.svd(c)
            for limit in [0.0, 0.01, 0.8, 5.0]:
                expected = (u * np.minimum(sv, limit)) @ v
                actual = np.asarray(project(*c.ravel(), limit)).reshape(2, 2)
                np.testing.assert_allclose(actual, expected, atol=1.0e-12)

    def test_reoptimised_limit_certificate(self):
        from orbit_limit import solve

        rng = np.random.default_rng(32)
        for _ in range(64):
            r = np.linalg.qr(rng.normal(size=(8, 4)))[1]
            z = rng.normal(size=4)
            sv = np.linalg.svd(r, compute_uv=False)
            limit = rng.uniform(0.015, 0.9)
            gain, *coeff, steps = solve(
                r, *z, limit, sv[0] ** -2, (sv[0] - sv[-1]) / (sv[0] + sv[-1]), 0.0, 1.0e-12
            )
            x = np.asarray(coeff)
            y = r @ x
            self.assertLessEqual(np.linalg.norm(x.reshape(2, 2), ord=2), limit + 1.0e-12)
            self.assertAlmostEqual(2 * z @ y - y @ y, gain, places=10)
            grad = (r.T @ (z - y)).reshape(2, 2)
            certificate = y @ y + 2 * limit * np.linalg.svd(grad, compute_uv=False).sum()
            self.assertLess(abs(certificate - gain), 1.0e-5)
            self.assertLess(steps, 4000)
            scale = min(1.0, limit / np.linalg.norm(np.linalg.solve(r, z).reshape(2, 2), ord=2))
            self.assertGreaterEqual(gain + 1.0e-10, (z @ z) * scale * (2 - scale))

    def test_optimal_search_and_bound(self):
        from orbit_limit import arbitrary_signal_bound, basis, best_fit, simulate

        d = mock(50)
        s = Scan(d, design(d), low=20.0, high=300.0)
        system = basis(s)
        limit = reflex(s.period, 4.0, 50.0, 35.0)
        j, gain, coef, _ = best_fit(s, limit, system)
        self.assertGreaterEqual(gain + 1.0e-8, clipped(s.gain, s.alpha, limit).max())
        self.assertLessEqual(gain, s.gain.max() + 1.0e-8)
        orbit = wave(d, s.period[j]) @ coef
        alt = Scan(d.assign(y=d.y - orbit), design(d), build=False)
        self.assertAlmostEqual(s.chi - alt.chi, gain, places=8)
        self.assertGreaterEqual(arbitrary_signal_bound(s, limit[j]) + 1.0e-8, gain)
        rng = np.random.default_rng(817)
        noise = s.noise(rng, 17, "gaussian")
        raw = simulate(s, limit, system, noise, chunk=7)
        full = simulate(s, limit * 1.0e5, system, noise, chunk=7)
        rad = capped_null(s, coefficients(s), limit, noise, chunk=7)
        self.assertTrue(np.all(raw >= rad - 1.0e-5))
        self.assertTrue(np.all(raw <= full + 1.0e-6))
        np.testing.assert_allclose(full, s.maxima(noise), atol=1.0e-5)
        for j in range(3):
            alt = Scan(d.assign(y=noise[:, j] * s.sigma), design(d), low=20.0, high=300.0)
            fitted = best_fit(alt, limit, system)
            self.assertAlmostEqual(raw[j], score(fitted[1] / alt.chi, alt.df0), places=6)

    def test_eccentric_template_and_search(self):
        from eccentric import ellipse
        from orbit_limit import best_fit, simulate

        d = mock(66)
        s = Scan(d, design(d), low=30.0, high=300.0)
        ecc, ph = 0.6, 0.625
        parts = ellipse(s, ecc, ph)
        allowed = np.full(len(s.freq), 1.0e4)
        j, gain, coeff, _ = best_fit(s, allowed, parts)
        y = d.y.to_numpy() / s.sigma
        projs = []
        for p in s.period:
            w = wave(d, p, ecc, -ph * p) / s.sigma[:, None]
            a = np.column_stack([s.w, w])
            projs.append(s.chi - np.linalg.lstsq(a, y, rcond=None)[1][0])
        self.assertEqual(j, np.argmax(projs))
        self.assertAlmostEqual(gain, max(projs), places=8)
        delta = wave(d, s.period[j], ecc, -ph * s.period[j]) @ coeff
        alt = Scan(d.assign(y=d.y - delta), design(d), build=False)
        self.assertAlmostEqual(s.chi - alt.chi, gain, places=8)
        # A known eccentric injection, an out-of-grid phase refusal and
        # invariance of the circular solution under a phase rotation.
        j0 = len(s.freq) // 3
        p0 = s.period[j0]
        orbit = wave(d, p0, ecc, -ph * p0) @ np.array([2.0, -1.0, 3.0, 1.0])
        injected = Scan(d.assign(y=d.y + orbit), design(d), low=30.0, high=300.0)
        self.assertEqual(best_fit(injected, allowed, parts)[0], j0)
        with self.assertRaises(ValueError):
            ellipse(s, 0.5, 1.0)
        limits = reflex(s.period, 5.0, 34.0, 30.0)
        noise = s.noise(np.random.default_rng(644), 11, "wild")
        np.testing.assert_allclose(
            simulate(s, limits, ellipse(s, 0.0, 0.25), noise),
            simulate(s, limits, ellipse(s, 0.0, 0.0), noise),
            atol=1.0e-8,
        )

    def test_repeated_eccentric_cycles(self):
        from eccentric import ellipse

        d = mock(58)
        s = Scan(d, design(d), build=False)
        s.build(np.linspace(0.98, 1.0, 190))
        e, ph = 0.60, 0.875
        q, r, _, _ = ellipse(s, e, ph)
        # Independently solve Kepler's equation by bisection on its monotone
        # unreduced residual, including positive and negative near-900 cycles.
        p = s.period[:, None]
        m = 2 * np.pi * (s.t / p + ph)
        low, high = m - e, m + e
        for _ in range(60):
            z = (low + high) * 0.5
            keep = z - e * np.sin(z) < m
            low[keep] = z[keep]
            high[~keep] = z[~keep]
        a, b = np.cos(z) - e, np.sin(z) * np.sqrt(1 - e ** 2)
        u, v = d[["u", "v"]].to_numpy().T / s.sigma
        expected = np.stack([a * u, b * u, a * v, b * v], axis=2)
        n = len(s.t)
        fitted = q.reshape(-1, 4, n).transpose(0, 2, 1) @ r
        truth = s.resid(expected.transpose(1, 0, 2).reshape(n, -1)).reshape(n, -1, 4)
        np.testing.assert_allclose(fitted, truth.transpose(1, 0, 2), atol=1.0e-10)

    def test_shared_window_endpoint(self):
        from long_sensitivity import WINDOWS, correct

        sims = np.tile(np.linspace(0.0, 2.0, 50), (3, 1))
        rows = [
            dict(source_id="1", window=w, score=1.0, grid_day=300.0, n_null=50) for w in WINDOWS
        ]
        data, _ = correct(rows, {"wild": sims, "gaussian": sims})
        np.testing.assert_array_equal(data.winner, [True, False, False])
        np.testing.assert_array_equal(data.wild_rank_union.notna(), data.winner)
        np.testing.assert_allclose(data.gaussian_union, tail(sims[0], 1.0))

    def test_combined_windows(self):
        from long_sensitivity import WINDOWS, correct

        rng = np.random.default_rng(99)
        sims = rng.normal(size=(6, 50))
        values = np.array([0.4, 0.7, 0.3, 1.2, 1.9, 1.95])
        records = [
            dict(source_id=str(i // 3), window=WINDOWS[i % 3], score=y, n_null=50)
            for i, y in enumerate(values)
        ]
        data, summary = correct(records, {"wild": sims, "gaussian": sims})
        self.assertEqual(summary["n_sources"], 2)
        np.testing.assert_array_equal(data.winner, [False, True, False, False, False, True])
        for i, row in data.iterrows():
            self.assertEqual(row.wild_union, tail(sims.max(axis=0), values[i]))
            self.assertEqual(row.gaussian_window, tail(sims[i % 3 :: 3].max(axis=0), values[i]))
            self.assertEqual(
                row.wild_source_union,
                tail(sims[i // 3 * 3 : i // 3 * 3 + 3].max(axis=0), values[i]),
            )
        with self.assertRaises(ValueError):
            correct(records[::-1], {"wild": sims, "gaussian": sims})
        with self.assertRaises(ValueError):
            correct(records[:-1], {"wild": sims, "gaussian": sims})

    def test_long_recovery_vs_independent_fits(self):
        from long_sensitivity import estimate
        from orbit_limit import basis, best_fit

        d = mock(61)
        s = Scan(d, design(d), low=300.0, high=835.0, oversample=20)
        projected = basis(s)
        limits = reflex(s.period, 5.0, 50.0, 62.0)
        noise = s.noise(np.random.default_rng(97), 8, "gaussian")
        signal = wave(d, 510.0) @ orientations(np.random.default_rng(23), 8)
        inputs = s.resid(noise + signal / s.sigma[:, None])
        scores, periods = estimate(s, projected, limits, inputs)
        for k in range(noise.shape[1]):
            y = noise[:, k] * s.sigma + signal[:, k]
            alt = Scan(d.assign(y=y), design(d), low=300.0, high=835.0, oversample=20)
            j, gain, _, _ = best_fit(alt, limits, basis(alt))
            self.assertEqual(periods[k], alt.period[j])
            self.assertAlmostEqual(scores[k], score(gain / alt.chi, alt.df0), places=6)

    def test_reciprocal_observations(self):
        from resolved import shape, stack, unambiguous
        from sips import BRIGHT, FAINT, IDS, radial_model

        a = mock(60)
        b = a.copy()
        b["y"] += np.random.default_rng(205).normal(size=len(a))
        b["sigma"] *= 2.0
        frames = {BRIGHT: a, FAINT: b}
        options = {sid: (2, None) for sid in IDS}
        ab, scales = stack(frames, options, BRIGHT)
        ba, _ = stack(frames, options, FAINT)
        self.assertEqual(ab.df0, len(a) + len(b) - 15)
        np.testing.assert_allclose(ab.z, ba.z, atol=1.0e-10)
        np.testing.assert_allclose(ab.x, ba.x, atol=1.0e-12)
        self.assertNotEqual(scales[BRIGHT], scales[FAINT])
        p = 83.225
        orbit = wave(ab.data, p) + wave(ba.data, p)
        np.testing.assert_allclose(orbit, np.repeat(wave(a, p), 2, axis=0))
        np.testing.assert_allclose(shape(a, (p, 0.43, 13.0)), wave(a, p, 0.43, 13.0), atol=1.0e-12)
        high = shape(a, (1.0106495264376836, 0.985, -0.017859876597642543))
        self.assertTrue(np.isfinite(high).all())
        # The fitted degree of freedom is signed relative acceleration.
        ab, first = radial_model(frames, BRIGHT, (0.043, 0.038), np.array([1.0, 0.0]))
        ba, second = radial_model(frames, FAINT, (0.043, 0.038), np.array([1.0, 0.0]))
        np.testing.assert_allclose(ab.z, ba.z)
        self.assertAlmostEqual(first["accel_fit"], second["accel_fit"])
        for sid, data, scale in [(BRIGHT, a, 0.038 / 0.081), (FAINT, b, -0.043 / 0.081)]:
            side = ab if sid == BRIGHT else ba
            k = np.hypot(side.data.u, side.data.v) > 0.0
            x = (data.day.to_numpy() - EPOCH) / YEAR
            np.testing.assert_allclose(side.x[k, -1], 0.5 * x * x * data.u.to_numpy() * scale)
        normal = unambiguous(a, b)
        duplicate = unambiguous(a, pd.concat([b, b.iloc[:1]]))
        self.assertEqual((len(normal[0]), len(duplicate[0]), duplicate[2]), (60, 59, 2))

    def test_binary_reference_motion(self):
        from resolved import contrast, stack

        a = mock(74)
        b = a.copy()
        b["colour"] = np.cos(b.day)
        b["y"] = design(b) @ np.array([0.2, 45.0, 12.0, -3.0, 41.0, 0.5, 1.0, 0.3])
        random = np.random.default_rng(3)
        b["y"] += random.normal(size=len(b)) * b.sigma
        shape = (187.75, 0.63, 45.0)
        b["y"] += wave(b, *shape) @ np.array([5.0, 18.0, 3.0, 4.0])
        a["y"] += wave(a, 85.22) @ np.array([1.0, 2.0, 1.0, 1.0])
        a["source_id"] = "1"
        b["source_id"] = "2"
        data = {"1": a, "2": b}
        opt = {"1": (2, None), "2": (2, shape)}
        combined, _ = stack(data, opt, "1")
        self.assertGreater(combined.fixed(85.22)["score"], 10.0)
        check = contrast(data, opt, "1", "2", {"interest": 85.22, "other": 124.0})
        self.assertEqual(check["diff_status"], "test")
        self.assertGreater(check["interest_diff_score"], check["other_diff_score"] + 4.0)

    def test_continuous_signal_floors(self):
        from evidence import arbitrary_floor, limits, reward, support
        from orbit_limit import arbitrary_signal_bound

        d = mock(47)
        s = Scan(d, design(d), build=False)
        gain, product = reward(s, 7.5)
        self.assertAlmostEqual(score(gain / s.chi, s.df0), 7.5, places=8)
        self.assertAlmostEqual(gain, product * (2.0 - product / s.chi), places=10)
        axis = arbitrary_floor(s, gain)
        self.assertLess(arbitrary_signal_bound(s, axis), gain)
        rng = np.random.default_rng(633)
        for high in (30.0, 300.0, s.span):
            top, checked, end = support(s, high)
            p = np.r_[high, np.exp(rng.uniform(-5.0, np.log(high), 2048))]
            t = 2 * np.pi * s.t / p[:, None]
            dirs = d[["u", "v"]].to_numpy() * (s.z / s.sigma)[:, None]
            m = np.stack([np.sin(t) @ dirs, np.cos(t) @ dirs], axis=1)
            measured = np.linalg.svd(m, compute_uv=False).sum(axis=1) * p ** (2.0 / 3.0)
            self.assertGreaterEqual(top, np.max(measured))
            self.assertGreater(checked, 0)
            self.assertGreater(end, 1.0 / high)
        # The static -a e term is in the column space of the fitted position.
        for e in (0.0, 0.4, 0.75, 0.96):
            c = orientations(rng, 1).ravel() * axis
            shift = wave(d, 17.31, e, 5.0) @ c
            centred = shift + e * (d.u.to_numpy() * c[0] + d.v.to_numpy() * c[2])
            self.assertLessEqual(np.max(abs(centred)), axis * (1.0 + 1.0e-10))
            z = s.resid(shift / s.sigma)
            np.testing.assert_allclose(z, s.resid(centred / s.sigma), atol=1.0e-10)
            self.assertLess(2.0 * s.z @ z - z @ z, gain)
        row = next(limits(s, 7.5, 46.0, 67.0))
        self.assertGreaterEqual(row["circular_floor_mj"], row["any_e_floor_mj"] - 1.0e-8)

    def test_closed_path_certificate(self):
        from evidence import folded_support
        from resolved import shape

        d = mock(43)
        s = Scan(d, design(d), build=False)
        bound, cells = folded_support(s)
        self.assertGreater(cells, 3)
        rng = np.random.default_rng(558)
        gaps = s.t[:, None] - s.t
        p = np.r_[
            s.span,
            s.span / 2,
            gaps[(gaps > s.span / 2) & (gaps < s.span)],
            rng.uniform(0.5 * s.span, s.span, 80),
        ]
        for day, e, phase in zip(
            p, rng.choice([0.0, 0.3, 0.6, 0.97, 0.9999], len(p)), rng.random(len(p))
        ):
            # Worst allowed sky orientation for this phase and e, without
            # using the partial-sum expression.
            orbit = shape(d, (day, e, -phase * day))
            cross = (s.z / s.sigma @ orbit).reshape(2, 2)
            value = np.linalg.svd(cross, compute_uv=False).sum() * day ** (2.0 / 3.0)
            self.assertLessEqual(value, bound)
        # For this artificial nonorthogonal vector the constant focal
        # offset must be removed explicitly. The bound uses centred paths.
        s.z = s.z + 3.0 * d.u.to_numpy()
        bound, _ = folded_support(s)
        centred = shape(d, (s.span, 0.95, 0.0))
        centred[:, [0, 2]] += 0.95 * d[["u", "v"]].to_numpy()
        cross = (s.z / s.sigma @ centred).reshape(2, 2)
        self.assertLessEqual(np.linalg.norm(cross, ord="nuc") * s.span ** (2.0 / 3.0), bound)

    def test_common_trial_projections(self):
        from mass_scenarios import options, trial_matrix

        d = mock(55)
        s = Scan(d, design(d), low=40.0, high=300.0)
        inv = coefficients(s)
        limits = np.stack(
            [reflex(s.period, m, h, 39.0) for _, h, m, _ in options(22.0, 64.0, "model")]
        )
        for law in ("wild", "gaussian"):
            draws = s.noise(np.random.default_rng(16), 17, law)
            grouped = trial_matrix(s, inv, limits, draws, chunk=6)
            separate = np.stack([capped_null(s, inv, limit, draws, chunk=6) for limit in limits])
            np.testing.assert_allclose(grouped, separate, atol=1.0e-9)
            self.assertTrue(np.all(np.diff(grouped[[4, 3, 0, 2]], axis=0) >= -1.0e-8))

    def test_imaging_offsets(self):
        from crowding import REF_MJD, offsets, ps1_comparisons

        star = dict(ra=120, dec=60, pmra=120, pmdec=-320)
        east, north = offsets(star, 120 + 0.24 / 3600, 60 - 0.32 / 3600, REF_MJD + 365.25)
        np.testing.assert_allclose([east, north], [0.0, 0.0], atol=1.0e-9)

        def detection(obj, band, ra):
            return dict(
                objID=obj,
                filterID=str(band),
                obsTime=str(55000 - band * 0.02),
                ra=ra,
                dec=60,
                imageID=str(band),
                detectID=obj + str(band),
            )

        rows = [
            detection("10", 4, 120.0),
            detection("10", 5, 120.0 + 0.5 / 3600),
            detection("90", 4, 120.001),
            detection("90", 5, 120.001),
            detection("92", 4, 120.002),
        ]
        a, b = ps1_comparisons(rows, "10")
        self.assertTrue(a["is_target"])
        self.assertAlmostEqual(a["shift_arcsec"], 0.25)
        self.assertAlmostEqual(a["pa_deg"], 90)
        self.assertAlmostEqual(a["minutes"], 28.8)
        self.assertEqual(b["shift_arcsec"], 0.0)

    def test_alignment_with_one_dimensional_signal(self):
        from crowding import aligned_fit

        d = mock()
        p = 831.9
        pa = np.deg2rad(138.0)
        d = d.assign(
            y=5.0
            * (d.u * np.sin(pa) + d.v * np.cos(pa))
            * np.cos(2 * np.pi * (d.day - EPOCH) / p - 0.8)
        )
        s = Scan(d, design(d), low=300.0, high=1550.0, oversample=40)
        exact = aligned_fit(s, 138.0, p)
        cross = aligned_fit(s, 48.0, p)
        self.assertAlmostEqual(exact["aligned_gain"], s.chi, places=8)
        self.assertAlmostEqual(exact["aligned_axis_mas"], 5.0, places=5)
        self.assertLess(cross["aligned_gain"], 0.5 * exact["aligned_gain"])

    def test_nearby_photometry(self):
        from neighbour_flux import nearby_flux

        d = mock()
        n = len(d)
        phot = pd.DataFrame(
            dict(
                g_obs_time=d.day + 2.0 / 86400,
                g_flux=np.arange(n) + 100.0,
                g_flux_error=np.ones(n),
                g_n_obs=np.full(n, 8),
            )
        )
        phot.loc[0, "g_n_obs"] = 2
        phot.loc[1, "g_flux_error"] = 0
        phot.loc[2, "g_obs_time"] -= 100.0 / 86400
        i, j, flux, err, dt = nearby_flux(d, phot, "g")
        np.testing.assert_array_equal(i, j)
        np.testing.assert_array_equal(i, np.arange(3, n))
        np.testing.assert_allclose(dt, 2.0, atol=1.0e-5)
        duplicated = pd.concat([phot, phot.iloc[[5]]])
        self.assertRaises(ValueError, nearby_flux, d, duplicated, "g")

    def test_eccentric_rv_circular_limit(self):
        from types import SimpleNamespace

        from eccentric_noise import orbit_rv
        from velocities import EXPERIMENTS, contrast, obs, velocity

        rv = pd.DataFrame(
            dict(
                hjd_minus_2400000=[57967.0, 58207.0, 58261.0],
                rv_kms=[-12.4, -11.6, -11.7],
                plus_kms=[0.8, 0.9, 0.9],
                minus_kms=[0.7, 1.0, 1.0],
            )
        )
        coeff = [0.4, 0.1, -0.2, 0.2]
        orbit = SimpleNamespace(
            grid_day=80.0,
            ecc=0.0,
            phase=0.0,
            parallax_mas=25.0,
            A=coeff[0],
            F=coeff[1],
            B=coeff[2],
            G=coeff[3],
            score=3.0,
            axis_mas=np.linalg.norm(np.reshape(coeff, (2, 2)), 2),
        )
        predictions = list(orbit_rv(orbit, rv))
        self.assertEqual(len(predictions), 2 * len(EXPERIMENTS))
        for r in predictions:
            dt, y, sigma = obs(rv, r["jitter"], r["time_shift"])
            vel = velocity(coeff, orbit.grid_day, orbit.parallax_mas, dt)[0]
            zero, resid = contrast(y - r["sign"] * vel, sigma)
            self.assertAlmostEqual(zero, r["gamma"], places=10)
            self.assertAlmostEqual(resid @ resid, r["chi2"], places=10)
            self.assertAlmostEqual(np.ptp(vel), r["rv_span"], places=10)

    def test_eccentric_noise_mixture(self):
        from scipy.special import logsumexp

        from eccentric_joint import blend, mixtures
        from shared_noise import SPECS

        d = mock(65)
        d.day = np.sort(np.r_[d.day.values[:55], d.day.values[:10] + 0.03])
        s = Scan(d, design(d), build=False)
        models, weights = mixtures(s, 27.0)
        rng = np.random.default_rng(4441)
        signals = np.vstack([np.zeros(len(d)), rng.normal(scale=0.14, size=(9, len(d)))])
        result = blend(s, (models, weights), signals)
        np.testing.assert_allclose(result[:, :, 0], 1.0, atol=1.0e-10)
        np.testing.assert_allclose(
            result[:, 1, :],
            weights[:, 0, None] * result[:, 0, :] + (1.0 - weights[:, 0, None]) * result[:, 2, :],
            rtol=1.0e-9,
        )
        # Independent dense GLS with an explicitly whitened residual. This
        # also checks the null-posterior covariance weights in the ratio.
        logs = []
        for gap, rho in SPECS:
            label = blocks(s.t, gap)
            cov = (1 - rho) * np.eye(len(d)) + rho * (label[:, None] == label[None, :])
            chol = np.linalg.cholesky(cov)
            x = np.linalg.solve(chol, s.w)
            y = np.linalg.solve(chol, ((d.y.to_numpy() - signals) / s.sigma).T)
            err = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
            chisq = (err * err).sum(axis=0)
            norm = -np.log(np.diag(chol)).sum() - 0.5 * np.linalg.slogdet(x.T @ x)[1]
            logs.append(norm - 0.5 * np.array([chisq, s.df0 * np.log(chisq)]))
        logs = np.stack(logs, axis=1)
        prior = np.r_[0.5, np.full(len(SPECS) - 1, 0.5 / (len(SPECS) - 1))]
        for j, part in enumerate([slice(0, 1), slice(None), slice(1, None)]):
            joint = logsumexp(logs[:, part] + np.log(prior[part])[None, :, None], axis=1)
            np.testing.assert_allclose(result[:, j], np.exp(joint - joint[:, 0, None]), rtol=1.0e-8)

    def test_predictive_draws(self):
        from shared_noise import common, simulate

        d = mock()
        keep = np.arange(len(d)) % 3 != 0
        s = Scan(d[keep], design(d[keep]), build=False)
        draws, groups = simulate(s, keep, common(d, "17", 4096), 18.0)
        repeated, _ = simulate(s, keep, common(d, "17", 4096), 18.0)
        np.testing.assert_array_equal(draws, repeated)
        self.assertAlmostEqual(sum(r["post_weight"] for r in groups), 1.0, places=10)
        self.assertEqual(sum(r["draws"] for r in groups), draws.shape[1])
        expected = (
            sum(r["post_weight"] * r["best_scale"] ** 2 for r in groups) * s.df0 / (s.df0 - 2)
        )
        self.assertLess(abs(np.mean(draws ** 2) / expected - 1), 0.04)


class SurveyAuditTests(unittest.TestCase):
    def test_visit_reconstruction(self):
        from transit_series import decompose

        d = mock()
        p = 81.6
        coef = np.array([0.67, -0.12, 0.15, 0.33])
        signal = wave(d, p) @ coef
        x = design(d)
        s = Scan(d, x, build=False)
        obs = decompose(s, p, coef)
        alt = Scan(d.assign(y=d.y - signal), x, build=False)
        np.testing.assert_allclose(obs["orbital_al_mas"], signal)
        np.testing.assert_allclose(obs["residual_mas"], alt.z * s.sigma, atol=1.0e-11)
        np.testing.assert_allclose(
            obs["projected_orbit_mas"], (s.z - alt.z) * s.sigma, atol=1.0e-11
        )
        self.assertAlmostEqual(obs["gain"].sum(), s.chi - alt.chi, places=9)
        self.assertGreater(np.max(np.abs(signal - obs["projected_orbit_mas"])), 0.001)

    def test_input_identity_after_copy(self):
        import os
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from download import get

        with TemporaryDirectory() as folder:
            root = Path(folder)
            source = root / "pair.csv"
            source.write_text("source_id,transit_id,n\n423,55,2\n")
            link = "https://example.invalid/pair"
            saved = get(root, "pair", link, False, ["423"])
            os.utime(source, (100000, 100000))
            self.assertEqual(get(root, "pair", link, True, ["423"]), saved)
            with self.assertRaises(ValueError):
                get(root, "pair", link + "2", True, ["423"])
            with self.assertRaises(ValueError):
                get(root, "pair", link, True, ["423", "424"])
            source.write_text("source_id,transit_id,n\n423,55,3\n")
            with self.assertRaises(ValueError):
                get(root, "pair", link, True, ["423"])

    def test_resolved_pair_checks(self):
        from additional import relation

        base = dict(
            ra=359.9995,
            dec=0.0,
            parallax=20.0,
            parallax_error=0.1,
            pmra=121.0,
            pmdec=-197.0,
            pmra_error=0.2,
            pmdec_error=0.2,
            phot_g_mean_mag=20.0,
            phot_rp_mean_mag=18.0,
            unreliable_astrometry=False,
            ruwe=1.0,
            ipd_frac_multi_peak=2.0,
        )
        host = pd.Series(base)

        def compare(**changes):
            other = pd.Series({**base, "ra": 0.0005, **changes})
            return relation("1", "2", host, other, 20.0)

        self.assertAlmostEqual(compare()["sep_arcsec"], 3.6, places=5)
        self.assertAlmostEqual(compare()["projected_au"], 180.0, places=3)
        self.assertEqual(compare()["pair_check"], "consistent")
        self.assertEqual(compare(parallax=21.45)["pair_check"], "parallax")
        self.assertEqual(compare(pmra=200.0)["pair_check"], "motion")
        self.assertEqual(compare(ra=0.1)["pair_check"], "very wide")
        self.assertEqual(compare(pmdec=np.nan)["pair_check"], "unverified")

    def test_time_block_prediction(self):
        from eccentric_checks import predict

        d = mock(73)
        x = design(d)
        c = np.array([1.6, -0.26, 0.4, -0.9])
        p, e, ph = 83.0, 0.6, 0.75
        peak = dict(day=p, ecc=e, phase=ph, **dict(zip("AFBG", c)))
        signal = wave(d, p, e, -ph * p) @ c
        d["y"] = x @ np.arange(x.shape[1]) + signal
        keep = np.arange(len(d)) < 52
        truth = predict(d, x, keep, peak, 30.0)
        self.assertLess(truth["wave_error"], 1.0e-20)
        self.assertGreater(truth["gain"], 0.0)
        # Alter only the withheld epochs by a baseline vector. Fitting the
        # held-out nuisance parameters (even once) would hide this offset.
        residual = x[~keep, 0] * 1.5
        d.loc[~keep, "y"] += residual
        changed = predict(d, x, keep, peak, 30.0)
        expected = np.sum((residual / d.sigma.to_numpy()[~keep]) ** 2)
        self.assertAlmostEqual(changed["wave_error"], expected, places=9)
        self.assertAlmostEqual(changed["gain"], changed["null_error"] - expected, places=9)
        self.assertNotIn("gain", predict(d, x, np.ones(len(d), dtype=bool), peak, 30.0))

    def test_blind_forecast(self):
        from eccentric import SHAPES, ellipse
        from eccentric_checks import predict
        from forecast import forecast
        from orbit_limit import best_fit

        d = mock(46)
        x = design(d)
        full = Scan(d, x, build=False)
        keep = np.arange(len(d)) < 36
        y = np.column_stack([full.z, full.z, full.z + np.sin(full.t) * 0.22])
        y[~keep, 1] += 5.0
        stats = forecast(full, keep, y, 51.0, 35.0, low=110.0, high=200.0, oversample=2)
        np.testing.assert_array_equal(stats[2:, 0], stats[2:, 1])
        self.assertGreater(stats[1, 1], stats[1, 0])
        for k in range(y.shape[1]):
            alt = d.assign(y=y[:, k] * full.sigma)
            train = Scan(alt[keep], x[keep], low=110.0, high=200.0, oversample=2)
            limits = reflex(train.period, 13.0, 51.0, 35.0)
            choices = []
            for e, ph in SHAPES:
                j, g, c, _ = best_fit(train, limits, ellipse(train, e, ph))
                choices.append(
                    (g, dict(day=train.period[j], ecc=e, phase=ph, **dict(zip("AFBG", c))))
                )
            r = max(choices, key=lambda x: x[0])[1]
            prediction = predict(alt, x, keep, r, 35.0)
            np.testing.assert_allclose(
                stats[:, k],
                [
                    prediction["null_error"],
                    prediction["wave_error"],
                    r["day"],
                    r["ecc"],
                    r["phase"],
                ],
                atol=1.0e-6,
                rtol=1.0e-6,
            )

    def test_shared_injection_trial(self):
        from expanded_sensitivity import bank, inject, outcomes
        from orbit_limit import basis, best_fit

        d = mock(49)
        s = Scan(d, design(d), build=False)
        f = bank(s)
        for a, b, nfreq in [
            (1.0, 300.0, 5),
            (300.0, min(900.0, s.span / 2), 20),
            (300.0, s.span, 40),
        ]:
            local = Scan(d, design(d), low=a, high=b, oversample=nfreq)
            np.testing.assert_array_equal(np.isin(local.freq, f), True)
        # Compact grid, direct orbit fits and an identical noise-only trial.
        s.build(np.unique(np.r_[f[:50], 1.0 / 100.0]))
        cells = [(100.0, 1.0), (100.0, 5.0)]
        rng = np.random.default_rng(438)
        noise = rng.normal(size=(len(d), 7))
        orientation = orientations(rng, 7)
        plx = 50.0
        host = 42.0
        ctrl, cube = inject(s, plx, host, cells, noise, orientation)
        self.assertEqual(cube.shape, (3, 2, 7))
        for j, m in enumerate([0.0, 1.0, 5.0]):
            for sample_index in range(3):
                y = noise[:, sample_index] * s.sigma + wave(d, 100.0) @ orientation[
                    :, sample_index
                ] * reflex(100.0, m, host, plx)
                other = Scan(d.assign(y=y), design(d), build=False)
                other.build(s.freq)
                cap = reflex(s.period, 12.6, host, plx)
                k, g, _, _ = best_fit(other, cap, basis(other))
                self.assertAlmostEqual(
                    cube[j, 0, sample_index], score(g / other.chi, other.df0), places=7
                )
                self.assertAlmostEqual(cube[j, 1, sample_index], other.period[k], places=7)
        self.assertIn(ctrl[1], s.period)
        t = dict(
            source_id="100",
            name="toy",
            tier="test",
            formal_pair=True,
            mass_for_sim_mj=host,
            parallax_mas=plx,
        )
        rows = list(outcomes(t, s.span, cells, cube, 1.0, "formal"))
        for r in rows:
            self.assertEqual(r["correct"], r["reference_hits"] + r["added"] - r["lost"])
            self.assertEqual(r["fraction"], r["correct"] / 7.0)
        self.assertEqual(rows[0]["reference_hits"], rows[1]["reference_hits"])

    def test_ideal_amplitude_sensitivity(self):
        from scipy.stats import norm

        from scales import geometry, one

        d = mock(50)
        sample = (d, 2, None)
        s = Scan(d, design(d), build=False)
        m = s.resid(wave(d, 100.0) / s.sigma[:, None])
        rms, best = geometry(m)
        # Independent dense enumeration of both families of face-on rotations.
        a = np.linspace(0.0, 2 * np.pi, 10001)
        co, si = np.cos(a), np.sin(a)
        face = np.column_stack([np.array([co, -si, si, co]), np.array([co, si, si, -co])])
        self.assertAlmostEqual(best, np.linalg.norm(m @ face, axis=0).max(), places=6)
        # Average a product quadrature with exact second moments for a uniform
        # node, phase and cosine of inclination.
        cells = []
        for u in (-1 / np.sqrt(3.0), 1 / np.sqrt(3.0)):
            for q in np.arange(4) * np.pi * 0.5:
                for r in np.arange(4) * np.pi * 0.5:

                    def rot(x):
                        return np.array([[np.cos(x), -np.sin(x)], [np.sin(x), np.cos(x)]])

                    cells.append((rot(q) @ np.diag([1.0, u]) @ rot(r)).ravel())
        values = np.linalg.norm(m @ np.stack(cells).T, axis=0)
        self.assertLessEqual(values.max(), best + 1.0e-8)
        self.assertAlmostEqual(np.mean(values ** 2), rms ** 2, places=10)
        r = next(
            r
            for r in one(
                dict(source_id="900", name="mock", mass_for_sim_mj=40.0, parallax_mas=25.0),
                sample,
                "mock",
            )
            if r["period_d"] == 100.0 and r["moon_mj"] == 1.0
        )
        self.assertAlmostEqual(
            r["ideal_max_power"], norm.sf(norm.isf(0.01) - reflex(100.0, 1.0, 40.0, 25.0) * best)
        )
        self.assertLessEqual(r["retained_power"], 1.0)

    def test_predictive_overlap(self):
        from forecast import metrics

        data = np.zeros((5, 5, 2))
        data[:, 0] = 1.0
        data[:, 1, 0] = 0.5
        data[:, 1, 1] = [0.99, 0.3, 2.0, 2.0, 2.0]
        data[:, 2, 0] = [82.0, 83.0, 82.0, 81.0, 164.0]
        data[:, 2, 1] = [20.0, 40.0, 60.0, 80.0, 90.0]
        gain, success, overlap = metrics(data, np.full(5, 1700.0))
        np.testing.assert_array_equal(success, [5, 2])
        np.testing.assert_array_equal(overlap, [4, 1])
        self.assertAlmostEqual(gain[0], 0.5)
        self.assertLess(gain[1], 0.0)

    def test_full_grid_and_cache(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from eccentric import SHAPES, ellipse
        from orbit_limit import best_fit, simulate
        from survey_shapes import cache_path, evaluate

        d = mock(42)
        s = Scan(d, design(d), low=180.0, high=280.0, oversample=2)
        parts = blocks(d.day.to_numpy())
        group = (28, parts, int(parts[-1]) + 1)
        sid, n = "913", 7
        limits = reflex(s.period, 5.0, 48.0, 55.0)
        with TemporaryDirectory() as name:
            root = Path(name)
            direct = evaluate(root, sid, s, group, n, limits, False)
            store = evaluate(root, sid, s, group, n, limits, True)
            replay = evaluate(root, sid, s, group, n, limits, True)
            for k in direct:
                np.testing.assert_array_equal(direct[k], store[k])
                np.testing.assert_array_equal(direct[k], replay[k])
            a = cache_path(root, sid, s, group, n, limits)
            self.assertNotEqual(a, cache_path(root, sid, s, group, n, limits * 1.05))
            self.assertNotEqual(a, cache_path(root, sid, s, group, n + 1, limits))
            changed = d.copy()
            changed.loc[4, "y"] += 0.035
            t = Scan(changed, design(changed), low=180.0, high=280.0, oversample=2)
            self.assertNotEqual(a, cache_path(root, sid, t, group, n, limits))
            self.assertEqual(len(direct["fits"]), len(SHAPES))
            # Exactly one set of noise series must be reused across shapes.
            noise = draw(s, sid, group, "wild", n)
            simulated = []
            for row, (e, ph) in zip(direct["fits"], SHAPES):
                factors = ellipse(s, e, ph)
                simulated.append(simulate(s, limits, factors, noise))
                best = best_fit(s, limits, factors)
                self.assertEqual(row[0], best[0])
                np.testing.assert_allclose(row[5:9], best[2])
                self.assertEqual(row[9], tail(simulated[-1], row[2]))
            np.testing.assert_allclose(direct["wild"], np.max(simulated, axis=0))


if __name__ == "__main__":
    unittest.main()
