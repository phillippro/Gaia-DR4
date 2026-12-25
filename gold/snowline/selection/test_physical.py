"""Independent checks of the count, shape and epoch-likelihood calculations."""
import itertools
import unittest
import numpy as np
import pandas as pd

import model
import native
import orbit_integrals as oi
import physical
import volume_joint as vj


class Geometry(unittest.TestCase):
    def test_orientation_volume(self):
        # Check the physical-to-linear Jacobian independently with finite differences.
        def linear(x):
            size, ci, node, peri = x

            def rot(t):
                return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])

            return (rot(node) @ np.diag([size, size * ci]) @ rot(peri)).ravel()

        for ci in (-0.975, -0.2, 0.5, 0.993):
            x = np.array([0.147, ci, 1.234, 0.157])
            eps = np.eye(4) * 1.0e-6
            d = np.stack([(linear(x + h) - linear(x - h)) / (2.0e-6) for h in eps])
            self.assertAlmostEqual(abs(np.linalg.det(d)), x[0] ** 3 * (1.0 - ci ** 2), places=11)

    def test_dark_density(self):
        for m1 in (0.62, 1.23):
            m = np.array([1.0, 2.5, 9.0, 19.0, 44.0, 70.0])

            def fm(m):
                x = m / native.MJ
                return x ** 3 / (x + m1) ** 2

            actual, dark, _ = oi.jacobians(fm(m), m1)
            np.testing.assert_allclose(actual, m)
            eps = 1.0e-6
            derivative = np.log(fm(m * np.exp(eps)) / fm(m * np.exp(-eps))) / (6.0 * eps)
            np.testing.assert_allclose(
                derivative * dark * oi.LOG_M, [0, 1, 1, 1, 1, 0], rtol=1.0e-7
            )

    def test_twin_density(self):
        q = np.linspace(0.96001, 0.99999, 128)
        for h in (0.62, 1.23):

            def massfn(q):
                m1, m2, l = native.twin_masses(h, q)
                return (m1 + m2) * (m2 / (m1 + m2) - l / (1.0 + l)) ** 3

            z, dz = oi.photo_factor(q)
            np.testing.assert_allclose(z ** 3 * h, massfn(q), rtol=1.0e-9)
            eps = 1.0e-7
            diff = np.cbrt(massfn(q + eps) / h) - np.cbrt(massfn(q - eps) / h)
            np.testing.assert_allclose(diff / (2.0 * eps), dz, rtol=2.0e-8)
            _, _, twin = oi.jacobians(massfn(q), h)
            np.testing.assert_allclose(0.04 * twin * abs(dz) / z, 1.0, rtol=2.0e-9)
            self.assertTrue(np.all(dz < 0))
            self.assertTrue((oi.jacobians(massfn(q[:1]) * 1.2, h)[2] == 0).all())

    def test_analytic_jacobian(self):
        from precision import columns

        rng = np.random.default_rng(8613)
        t = rng.uniform(-2.7, 2.7, 90)
        psi = rng.uniform(0.0, 2.0 * np.pi, 90)
        pf = rng.normal(size=90)
        for e in (0.001, 0.5, 0.93):
            b = np.array([0.0, 0.0, 8.0, -35.0, 45.0, 1480.0, e, 2.0, 0.3, -0.25, -0.4, -0.33])
            J = columns(t, psi, pf, b, True)
            eps = np.array([1.0e-5] * 5 + [0.001, 1.0e-6, 1.0e-6] + [1.0e-5] * 4)
            d = np.array(
                [
                    (columns(t, psi, pf, b + h) - columns(t, psi, pf, b - h)) / (2.0 * a)
                    for a, h in zip(eps, np.diag(eps))
                ]
            ).T
            np.testing.assert_allclose(J, d, rtol=1.0e-6, atol=2.0e-8)

    def test_normalized_importance(self):
        z = np.array([0.1, 1.0, 3.0, 9.0])
        a, b, c, w = oi.weighted_component(np.log(z) + 5000.0, np.array([1.0, 2.0, 0.0, 1.0]))
        t = np.array([0.1, 2.0, 0.0, 9.0])
        t = t / t.sum()
        self.assertAlmostEqual(a - 5000.0, np.log(11.1))
        np.testing.assert_allclose(w, t)
        self.assertAlmostEqual(b, 1.0 / (t @ t))
        self.assertAlmostEqual(c, t.max())
        i = oi.systematic(w, 4096, np.random.default_rng(112))
        np.testing.assert_allclose(np.bincount(i) / 4096.0, w, atol=2.0 / 4096.0)


class Population(unittest.TestCase):
    def test_full_integration(self):
        """A posterior containing one exact orbit must give its intrinsic density ratio."""
        h = np.array([0.68, 0.9, 1.25])
        x = np.array([[1280.0, 0.2, 11.0], [1893.0, 0.64, 18.0], [760.0, 0.38, 3.2]])
        draws = np.broadcast_to(x[:, None, :, None], (3, 2, 3, 5))
        a = physical.population_weight(h, draws)
        d = pd.DataFrame(
            dict(
                host_msun=h,
                true_days=x[:, 0],
                true_e=x[:, 1],
                true_mj=x[:, 2],
                period_days=x[:, 0],
                stratum=np.arange(3),
                area=1.0,
            )
        )
        ref = model.Response(d)
        for i, law in enumerate(vj.LAWS):
            y = ref.weight(law) * (oi.LOG_M * oi.LOG_P) / vj.integral(h, law)
            np.testing.assert_allclose(a[i], np.stack([y, y], axis=1), rtol=1.0e-12)
        np.testing.assert_allclose(a[0], 1.0)

    def test_profile_matches_enumeration(self):
        rng = np.random.default_rng(2254)
        # One representative of every family keeps the same model masks as the real search.
        laws = tuple(next(l for l in vj.LAWS if l.family == name) for name in model.NAMES)
        s = rng.uniform(0.0003, 0.001, size=(len(laws), 12, vj.NBIN))
        t = rng.uniform(0.0003, 0.002, size=(12, vj.NBIN))
        b = rng.uniform(0.0, 0.0001, size=(12, vj.NBIN))
        c = vj.Components(s, b, t, np.zeros((len(laws) + 2, 12)))
        bank = vj.Bank(c, laws, u=[0.0, 0.005], grid=[0.0, 0.05, 0.25])
        y = np.array([rng.multinomial(1091, r) for r in c.rate(2, [0.05, 0.09, 0.12], 0.005)])
        for common in (False, True):
            best = bank.profile(y, common)[0]
            for k in range(len(laws)):
                values = []
                for u in bank.u:
                    for f in itertools.product(bank.grid * (1.0 - u), repeat=3):
                        if common and len(set(f)) != 1:
                            continue
                        values.append(np.sum(y * np.log(c.rate(k, f, u))))
                self.assertAlmostEqual(best[k], max(values), places=8)
        z = bank.score(np.stack([y, y]))
        np.testing.assert_allclose(z["deviance"][0], z["deviance"][1])
        self.assertTrue((z["deviance"] >= 0.0).all())
        self.assertEqual(bank.selections(y)["any"][0]["index"], z["best"][0])

    def test_pairing_integrals(self):
        k = {
            "dark_log": np.log([[4.0, 1.0], [3.0, 5.0]]),
            "twin_log": np.log([[2.0, 0.5], [3.0, 3.0]]),
        }
        w = np.array([[[1.0, 1.0], [1.0, 1.0]], [[1.0, 6.0], [5.0, 7.0]]])
        r = dict(physical.integrated(k, w))
        a, b, c = r["combined"]
        np.testing.assert_allclose(np.exp(a), [[1.0, 1.0], [2.0, 6.25]])
        np.testing.assert_allclose(np.exp(b), [0.5, 0.75])
        np.testing.assert_allclose(np.exp(c), [0.4, 0.25])

    def test_count_and_shape_identity(self):
        rng = np.random.default_rng(32478)
        s = rng.uniform(0.02, 0.24, size=(len(vj.LAWS), 12))
        t = rng.uniform(0.01, 0.12, size=12)
        b = rng.uniform(0.0, 0.01, size=12)
        n = np.full(12, 32)
        k = 1 + np.arange(12) % 3
        cell = np.repeat(np.arange(12), k)
        # When the only possible selected outcome is detection itself, integrating all
        # its parameters reduces exactly to the binomial likelihood, including misses.
        data = [np.log(a[..., cell]) for a in (s, t, b)]
        score = physical.likelihood("survey", data, cell, n, k, (s, t, b), True)
        u, grid = physical.design("survey")
        for i, l, a, j in [(0, 0, 1, 9), (7, 12, 2, 6), (11, 22, 2, 14)]:
            f = grid[a, j]
            p = f * s[l, i] + u[a] * t[i] + (1.0 - f - u[a]) * b[i]
            self.assertAlmostEqual(
                score[i, l, a, j], k[i] * np.log(p) + (n[i] - k[i]) * np.log(1.0 - p)
            )
        target = physical.likelihood("target", data, cell, None, k, (s, t, b), False)
        np.testing.assert_allclose(target, 0.0, atol=1.0e-12)
        for common in (True, False):
            train = np.arange(12) % 2 == 1
            val, pred, _, _ = physical.best_indices("survey", score, train, common)
            alt = score.copy()
            alt[~train] += rng.normal(size=alt[~train].shape)
            changed = physical.best_indices("survey", alt, train, common)
            np.testing.assert_allclose(val, changed[0])
            np.testing.assert_allclose(pred[train], changed[1][train])
            self.assertGreater(np.abs(pred - changed[1]).max(), 0.1)


if __name__ == "__main__":
    unittest.main()
