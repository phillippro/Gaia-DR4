"""Small numerical checks plus optional regressions on the downloaded inputs."""
import unittest
import numpy as np
from scipy.special import logsumexp
from observations import b, INPUT, OUT, RVFILES, velocities
from predict import scores, covariance, residual_matrix, projected, observed, groups, design
from doppler import basis, forecast_rv
from reduce import offsets


class Projection(unittest.TestCase):
    def test_rv_elliptic(self):
        t = np.array([2452307.0, 2452342.0, 2452500.0, 2452631.0, 2453047.0])
        a = np.array([[963, 0.95, 0.24, 0.871, 134.0], [821, 0.64, -0.26, -1.56, 98.0]])
        p, e, f, w, K = a.T
        z = basis(t, p, e, f)
        pred = (z @ (K[:, None, None] * np.stack([np.cos(w), np.sin(w)], axis=1)[:, :, None]))[
            :, :, 0
        ]
        np.testing.assert_allclose(pred, forecast_rv(a, t), atol=1e-9)
        self.assertTrue(np.isfinite(z).all())

    def test_orientation(self):
        a = np.array([[821.0, 0.84, -0.01, -1.4, 120.0], [963.0, 0.74, 0.2, 1.34, 99.0]])
        h = np.array([0.0, np.pi / 2, 0.4, -1.87])
        jd = np.array([2457054.0, 2457356.0, 2457705.0, 2458112.0])
        ci = np.array([-0.34, 0.13])
        node = np.array([1.12, -0.61])
        al, ac, amp = projected(a, ci, node, jd, h)
        for k, (p, e, f, w, K) in enumerate(a):
            par = [p, e, -b.TAU * f, w, K, ci[k], node[k]]
            east, north = 25.17 * b.reflex(jd, par)
            np.testing.assert_allclose(al[k], east * np.sin(h) + north * np.cos(h), atol=2e-12)
            np.testing.assert_allclose(ac[k], -east * np.cos(h) + north * np.sin(h), atol=2e-12)
            self.assertAlmostEqual(amp[k], 25.17 * b.reflex_axis(par))

    def test_schur_against_explicit(self):
        rng = np.random.default_rng(444)
        X = rng.normal(size=(20, 4))
        G = np.repeat(np.arange(7), [1, 2, 3, 5, 4, 4, 1])
        Y = rng.normal(size=(20, 3)) + X @ rng.normal(0, 150, (4, 3))
        S = rng.normal(0, 0.7, (157, 20))
        for rho in (0.0, 0.5):
            C = covariance(G, rho)
            full, ess, detail = scores(X, C, G, Y, S)

            def direct(train, valid):
                A = X[train]
                L = np.linalg.cholesky(C[np.ix_(train, train)])
                B = np.linalg.solve(L, A)

                def rss(sample):
                    z = np.linalg.solve(L, sample[train])
                    fit = np.linalg.lstsq(B, z, rcond=None)[0]
                    return ((z - B @ fit) ** 2).sum(axis=0), sample[valid] - X[valid] @ fit

                ref, base = rss(Y)
                alt, err = map(np.stack, zip(*(rss(Y - s[:, None]) for s in S)))
                z = -(len(A) - A.shape[1]) / 2 * np.log(alt / ref)
                w = np.exp(z - logsumexp(z, axis=0))
                return (
                    logsumexp(z, axis=0) - np.log(len(S)),
                    base,
                    (err * w[:, None, :]).sum(axis=0),
                )

            np.testing.assert_allclose(full, direct(G >= 0, G >= 0)[0], atol=1e-10)
            for k, j, ref, pred, tr, ef in detail:
                val, base, err = direct(G != k, G == k)
                np.testing.assert_allclose(tr, val, atol=2e-10)
                np.testing.assert_allclose(ref, base, atol=2e-10)
                np.testing.assert_allclose(ref - pred, err, atol=2e-10)
                self.assertTrue(np.all(ef >= 1))
            self.assertTrue(np.all(ess >= 1))

    def test_zero_and_nuisance(self):
        rng = np.random.default_rng(45)
        X = rng.normal(size=(21, 6))
        G = np.repeat(np.arange(7), 3)
        C = covariance(G, 0.5)
        R = residual_matrix(X, C)
        np.testing.assert_allclose(R @ X, 0, atol=1e-12)
        np.testing.assert_allclose(R @ C @ R, R, atol=1e-12)
        Y = rng.normal(size=(21, 1))
        S = np.vstack([np.zeros(len(X)), rng.normal(size=(7, 6)) @ X.T])
        F, ess, D = scores(X, C, G, Y, S)
        np.testing.assert_allclose(F, 0, atol=1e-12)
        np.testing.assert_allclose(ess, 8)
        for k, j, base, pred, z, e in D:
            np.testing.assert_allclose(pred, 0, atol=1e-12)
            np.testing.assert_allclose(z, 0, atol=1e-12)

    def test_detector_limit(self):
        t = np.arange(-2.0, 3.0)
        d = dict(t=t, w=t * 0 + 59, h=t, ac_scale=t * 0 + 176.8, shear_al=t * 0, shear_ac=t * 0)
        I = np.ones(len(t), bool)
        np.testing.assert_allclose(offsets(d, I, 12, "detector"), offsets(d, I, 12, "catalogue"))

    @unittest.skipUnless((INPUT / RVFILES[1]).exists(), "requires IPAC downloads")
    def test_public_rv(self):
        t, a, v, sa, sb = velocities()
        self.assertEqual((len(t), len(np.unique(np.floor(t)))), (149, 97))
        self.assertTrue(np.all(sa == 10) and np.all(sb == 600))

    @unittest.skipUnless((OUT / "transits.tsv").exists(), "requires data tables")
    def test_observed(self):
        d = observed()
        self.assertEqual((len(d["h"]), sum(d["n"]), max(d["group"])), (42, 371, 27))
        self.assertEqual(np.linalg.matrix_rank(design(d)), 10)
        np.testing.assert_array_equal(d["group"], groups(d))
        self.assertTrue(np.all(np.diff(d["t"]) > 0))


if __name__ == "__main__":
    unittest.main()
