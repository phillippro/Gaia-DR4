"""Data-free tests of the fitter, calibration, intervals and mass inversion."""
import unittest
import sys
import numpy as np
from fitter import DIR, TARGET, VAR, LL, WIDTH, fit, scan, hc2, masses, scale
from reduce import MIN_POWER, threshold, crossing, estimate, quantiles, wilson
from simulate import Injection, noise, geometry
from expected import invert, distribution, count_below
sys.path.insert(0, str(DIR.parent))
from test_joint import fixture
import orbit


def example(include_hst=True):
    model = fixture()
    if not include_hst:
        model = orbit.Model(model.rows[model.rows.host!='H'].reset_index(drop=True))
    order = np.lexsort((model.h, model.rows.block))
    host = np.array(['ABH'.index(h) for h in model.h])
    peer = np.arange(len(host)) ^ 1
    rows = np.column_stack((host, host, model.t, model.u, model.v, model.s, model.common))[order]
    rows[:, 1] = peer
    p = np.zeros(WIDTH)
    p[:model.npar] = np.array([26., .34, .5, .83, 83., -210., -2769., 359., 501.,
                                630., 960., -1090., -800., .1, -.2])[:model.npar]
    y = model.y[order]
    raw = np.column_stack((np.arange(len(y)), rows[:, 2:5], np.zeros(len(y))))
    d = dict(y=y, rows=rows, block=model.rows.block.to_numpy()[order], start=p,
             drift=False, independent=False, raw=raw)
    d['solution'], d['diag'], _ = fit(d)
    d['hc2'], d['leverage'] = hc2(d, d['diag'])
    return d


class SyntheticTests(unittest.TestCase):
    def test_injected_orbit(self):
        for joint in (True, False):
            d = example(joint)
            null = d['solution']
            self.assertAlmostEqual(d['leverage'].sum(), 15 if joint else 13, places=5)
            self.assertLess(d['diag'][:, 3].min(), 1e-6)
            self.assertAlmostEqual(null[3], .83, delta=.01)
            self.assertTrue((null[VAR] >= 0).all())
            self.assertGreater(masses(null)[0], masses(null)[1])
            if not joint:
                self.assertEqual(null[23], 0.)
            y, signs = noise(d, 'observed', 6, 1, 1)
            for h in (0, 1):
                a = Injection(d, geometry(0, 1, stage=6), signs, h, TARGET)
                z = a.add(y, .75)
                result = scan(d, z, [(h, TARGET)], keep=4)
                j, k = result['winner'][0]
                self.assertEqual(j, h)
                self.assertLess(abs(1./result['peaks'][0,j,k,0]-1/TARGET), .5/1900)
                self.assertGreater(result['states'][0, 2, LL]-result['states'][0, 0, LL], 12)
                self.assertTrue(np.isfinite(result['restarts']).all())
                self.assertAlmostEqual(a.alpha, scale(null, TARGET)[h])

    def test_noise_laws_and_seeds(self):
        d = example()
        d['solution'][VAR] = [.1, .15, .08, .6]
        for law in ['mixture', 'cluster', 'visit']:
            y, s = noise(d, law, 1, 2)
            a, b = noise(d, law, 1, 2)
            np.testing.assert_array_equal(y, a)
            np.testing.assert_array_equal(s, b)
            z, _ = noise(d, law, 2, 2)
            self.assertGreater(np.std(z-y), .1)
        self.assertFalse(np.array_equal(geometry(1), geometry(2)))
        geom = geometry(0, 50)
        for e in [0., .5]:
            a = Injection(d, geom, s, 0, TARGET, e)
            b = Injection(d, geom, s, 1, TARGET, e)
            h = d['rows'][:, 0] == 2
            np.testing.assert_allclose(a.unit[:, h], -b.unit[:, h])
            self.assertLessEqual(np.max(abs(a.unit)), 1.+e+1e-10)

    def test_empirical_noise_covariance(self):
        d = example()
        d['solution'][VAR] = [.1, .2, .01, .65]
        y, _ = noise(d, 'mixture', 5, 1, 3000)
        r = (y-d['y']+d['diag'][:, 0])[:, :128].reshape(-1, 2)
        # Robust central sample removes the simulated broad excursions.
        r = r[(np.abs(r)<3.5).all(axis=1)]
        self.assertAlmostEqual(np.cov(r.T)[0,1], .65, delta=.045)


class InversionTests(unittest.TestCase):
    def test_repeated_limit_inversion(self):
        rng = np.random.default_rng(4231)
        mass = np.arange(.02,.60,.02)
        scores = np.sort(mass[:,None]*100 + rng.normal(0,3,(len(mass),1500)), axis=1)
        # Include a tie, an unbracketed upper tail and values below the power floor.
        x = np.r_[-1e5, 0., 1., 20., 30., 45., scores[10,120], 1e5]
        actual = invert(mass, scores, x, 0.)
        direct = [crossing(mass, (scores>max(val,0.)).mean(axis=1), .95)[0] for val in x]
        np.testing.assert_array_equal(actual, direct)
        self.assertEqual(distribution(actual)['above_grid'], 1)
        self.assertEqual(count_below(actual, actual[1]), 0)
        self.assertEqual(count_below(actual, .5), 7)

    def test_last_crossing_and_bounds(self):
        x = [.1, .2, .3, .4]
        z = crossing(x, [[.7,.96,.94,.98], [.96,.97,.98,.99], [0,.4,.98,.93]], .95)
        self.assertAlmostEqual(z[0], .325)
        self.assertTrue(np.isneginf(z[1]))
        self.assertTrue(np.isposinf(z[2]))
        self.assertEqual(quantiles(z), (None, None))

    def test_order_statistic(self):
        x = np.arange(20000.)
        q, b = threshold(x, 3000, 91)
        self.assertEqual(q, 19800)
        self.assertLess(abs(np.median(b)-q), 2.)
        floor, _ = threshold(x, 3000, 94, MIN_POWER)
        self.assertTrue(.158 < floor/len(x) < .159)
        self.assertLessEqual(wilson(0, 5000)[0], 1.e-12)
        self.assertAlmostEqual(wilson(5000, 5000)[1], 1., places=12)

    def test_bootstrap_and_power_constraint(self):
        rng = np.random.default_rng(8)
        mass = np.arange(.01, .51, .01)
        n, reps = 200, 200
        values = rng.uniform(0, 1, size=n)[None, :] + 12*mass[:, None]
        z = dict(peak=values, fixed=values)
        correct = np.ones_like(values, dtype=bool)
        q = (4., np.full(reps,4.), 3., np.full(reps,3.), 2., np.full(reps,2.))
        r = estimate(mass, z, correct, 1., 1., q, True)
        self.assertAlmostEqual(r['pc95'], (2.-.05)/12., delta=.01)
        self.assertGreater(r['pc95'], r['data95'])
        self.assertEqual(r['any95'], r['blind95'])
        self.assertGreater(r['blind95'], r['blind50'])
        self.assertEqual(r['fixed95'], r['data95'])
        self.assertGreater(r['blind95_hi'], r['blind95_lo'])
        self.assertEqual(r, estimate(mass, z, correct, 1., 1., q, True))


if __name__ == '__main__':
    unittest.main()
