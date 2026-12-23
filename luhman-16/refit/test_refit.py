"""Numerical checks from independent dense linear algebra and the original fit."""
import unittest
from itertools import product
import numpy as np
from scipy.special import logsumexp

from fitter import DIR, LL, VAR, YEAR, TARGET, fit, masses, precision, scan
from prepare import prepare
from simulate import geometry, noise, Injection, groups
import orbit
import search


def dense_mixture(d, residual, var):
    """Direct Gaussian sums. No code from the compiled likelihood."""
    host = d['rows'][:, 0].astype(int)
    loglike = 0.
    W = np.zeros((len(residual), len(residual)))
    good = np.empty_like(residual)
    for b in np.unique(d['block']):
        i = np.flatnonzero(d['block'] == b)
        h = host[i]
        dim = len(i)
        hst = h[0] == 2
        terms, prec, labels = [], [], []
        for label in product([0, 1], repeat=1 if hst else dim):
            bad = np.broadcast_to(label, (dim,))
            cov = np.diag(d['rows'][i, 5]**2 + var[h] + (9. if hst else 900.)*bad)
            if not hst:
                cov += var[3]
            P = np.linalg.inv(cov)
            logprior = np.log(np.where(label, .05, .95)).sum()
            logdet = np.linalg.slogdet(2*np.pi*cov)[1]
            terms.append(logprior-.5*(logdet+residual[i]@P@residual[i]))
            prec.append(P)
            labels.append(1-bad)
        total = logsumexp(terms)
        prob = np.exp(terms-total)
        loglike += total
        W[np.ix_(i, i)] = np.einsum('i,ijk->jk', prob, prec)
        good[i] = prob@np.array(labels)
    return loglike, W, good


@unittest.skipUnless((DIR.parent/'observed'/'bedin2017.pdf').exists(), "Requires cached data")
class TestJoint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d, cls.m, cls.pilot = prepare(DIR.parent/'observed')
        cls.p = cls.d['solution']

    def test_sample_and_conversion(self):
        d = self.d
        np.testing.assert_array_equal(np.bincount(d['rows'][:, 0].astype(int)), [80, 75, 24])
        self.assertEqual(len(np.unique(groups(d, False))), 97)
        self.assertEqual(len(np.unique(groups(d, True))), 58)
        self.assertEqual(len(d['raw']), 1360+2*24)
        np.testing.assert_allclose(masses(self.p), [orbit.describe(self.p)[f'mass_{a}_mj'] for a in 'AB'])
        self.assertAlmostEqual(float(d['leverage'].sum()), 15., places=6)

    def test_pilot(self):
        d = dict(self.d, independent=True)
        p, z, _ = fit(d)
        self.assertAlmostEqual(p[LL], self.pilot.ll, places=6)
        np.testing.assert_allclose(p[:15], self.pilot.p, atol=6e-4)
        for h in range(2):
            q, _, _ = fit(d, p, host=h)
            check = orbit.fit(self.m, start=self.pilot, extra=self.m.wave("AB"[h], TARGET))
            self.assertAlmostEqual(q[LL], check.ll, places=6)
        self.assertGreater(self.p[LL], p[LL]+10.)

    def test_mixture_score_and_design(self):
        d = self.d
        p = self.p.copy()
        p[VAR] = [.27, .19, .04, .5]
        p[15:19] = [.1, -.22, -.17, .41]
        for host in range(2):
            x, z, s = fit(d, p, host=host, optimise=False)
            template = self.m.wave("AB"[host], TARGET)
            r = self.m.y - self.m.predict(p) - template@p[15:19]
            J = np.column_stack((self.m.jacobian(p[:15]), template))
            np.testing.assert_allclose(z[:, 0], r[d['order']], atol=1e-9)
            np.testing.assert_allclose(z[:, 4:], J[d['order']], atol=3e-6)
            ll, W, good = dense_mixture(d, r[d['order']], p[VAR])
            self.assertAlmostEqual(x[LL], ll, places=7)
            np.testing.assert_allclose(precision(d, z), W, atol=1e-9)
            np.testing.assert_allclose(z[:, 3], good, atol=1e-9)
            for j in range(4):
                v = np.eye(4)[j]*1e-6
                f1 = dense_mixture(d, r[d['order']], p[VAR]+v)[0]
                f2 = dense_mixture(d, r[d['order']], p[VAR]-v)[0]
                self.assertAlmostEqual((f1-f2)/2e-6, s[j], delta=3e-6)

    def test_optimum_and_restart(self):
        for host in [-1, 0, 1]:
            p, z, s = fit(self.d, self.p, host=host)
            self.assertLess(np.max(abs(s[p[VAR] > 0])), .001)
            self.assertTrue(np.all(s[p[VAR] == 0] <= .001))
            W = precision(self.d, z)
            self.assertLess(np.max(abs(z[:, 4:].T@W@z[:, 0])/np.linalg.norm(z[:, 4:], axis=0)), 2.e-4)
            for delta in (-.02, .02):
                init = self.d['start'].copy()
                init[:4] += delta*np.array([5., .1, 1., .2])
                init[VAR] = [1., 1., .25, .3]
                x, _, _ = fit(self.d, init, host=host)
                self.assertAlmostEqual(x[LL], p[LL], places=6)

    def test_injection_and_sign(self):
        d = self.d
        for law in ('mixture', 'cluster', 'visit', 'observed'):
            y, signs = noise(d, law, 1, 0, 6)
            if law == 'observed':
                np.testing.assert_array_equal(y[0], d['y'])
            np.testing.assert_array_equal(signs[:, d['rows'][:, 1].astype(int)], signs)
            geom = geometry(0, 6)
            for h in range(2):
                a = Injection(d, geom, signs, h, TARGET)
                np.testing.assert_allclose(a.add(y, 0), y, atol=2e-12)
                injected = a.add(y, 1./a.alpha)-y
                ref = self.m.wave('AB'[h], TARGET)@search.circular(*geom.T[:3])
                np.testing.assert_allclose(injected, ref[d['order']].T, atol=2e-4)
                np.testing.assert_array_equal(injected[:, d['rows'][:, 0] == 1-h], 0.)

    def test_screen_and_blinding(self):
        d = self.d
        y = d['y']
        a = scan(d, y, keep=5, screen=True)
        b = scan(d, y, targets=[(0, TARGET), (1, 28.31)], keep=5)
        np.testing.assert_array_equal(a['peaks'], b['peaks'])
        np.testing.assert_array_equal(a['states'], b['states'][:, :2])
        p = a['states'][0, 0]
        _, z, _ = fit(d, p, optimise=False)
        R = np.linalg.cholesky(precision(d, z)).T
        J, r = R@z[:, 4:], R@z[:, 0]
        Q = np.linalg.qr(J)[0]
        for h in range(2):
            for k in [0, 3, 111, 323, 571, -1]:
                X = R @ self.m.wave("AB"[h], 1/a['frequency'][k])[d['order']]
                q = np.linalg.qr(X-Q@(Q.T@X))[0]
                self.assertAlmostEqual(float(np.linalg.norm(q.T@r)**2),
                                       a['screen'][0, h, k], places=6)
        self.assertAlmostEqual(a['peaks'][0, 0, 0, 0], 28.31037, places=4)

    def test_hst_outlier_trap(self):
        # With only the narrow start, the null of this strong injection
        # labels every HST visit as an outlier and underestimates ln L.
        d = self.d
        y, signs = noise(d, 'cluster', 3, 3, 50)
        inj = Injection(d, geometry(3, 50, stage=3), signs, 0, 300.)
        z = inj.add(y, 2.35/inj.alpha)[11]
        warm, diag, _ = fit(d, self.p, z)
        self.assertTrue(np.all(diag[d['rows'][:, 0] == 2, 3] < .5))
        audit = scan(d, z, [(0, 300.)])
        new = audit['states'][0, 0]
        self.assertGreater(2*(new[LL]-warm[LL]), 80.)
        self.assertGreater(new[23], 2.)
        self.assertGreater(audit['restarts'][0, 0], 80.)
        self.assertEqual(audit['winner'][0, 0], 0)

    def test_each_realisation_refits(self):
        d = self.d
        y, signs = noise(d, 'mixture', 1, 1, 4)
        for host in (0, 1):
            z = Injection(d, geometry(1, 4), signs, host, 150.).add(y, .7)
            r = scan(d, z, targets=[(host, 150.)])
            self.assertTrue(np.all(r['states'][:, 1:, LL] > r['states'][:, :1, LL]))
            self.assertTrue(np.all(r['winner'][:, 0] == host))
            self.assertTrue(np.all(np.ptp(r['states'][:, :, 0], axis=0) > .01))
            self.assertTrue(np.all(np.ptp(r['states'][:, :, 24], axis=0) > .001))
            for i, row in enumerate(z):
                null, _, _ = fit(d, self.p, row)
                alt, _, _ = fit(d, null, row, host, 150.)
                np.testing.assert_allclose(r['states'][i, [0, 2], LL], [null[LL], alt[LL]], atol=2e-5)


if __name__ == '__main__':
    unittest.main()
