"""Offline unit tests plus integration checks when the frozen sample is present."""
from types import SimpleNamespace
import unittest
import numpy as np
import pandas as pd
from data import Epochs, design, group_id, orbit, inputs, array, solve
from fetch import ROOT, cache, verify, digest, fingerprint
from observations import centered, fixed, nested
from recovery import GRID, Search, amplitude, circular, reduce_many
from rv_check import fit

WORK = ROOT/'work'


class Synthetic(unittest.TestCase):
    def test_group_boundaries(self):
        np.testing.assert_array_equal(group_id(np.array([0,6,12,20,21])/365.25), [1,1,1,2,2])
        with self.assertRaises(ValueError):
            group_id(np.array([1,0]))

    def test_arrays(self):
        sm = pd.Series(['(999, true, false, null, 4, 5, 6, 7, 8, 9)'])
        np.testing.assert_allclose(array(sm), [[1,0,np.nan,4,5,6,7,8,9]])
        with self.assertRaises(ValueError):
            array(sm, sm=False)
        np.testing.assert_allclose(array(pd.Series(['(1,2,3,4,5,6,7,8,9)']), False), [np.arange(1,10)])

    def test_cache(self):
        a = b'x,y\n1,2\n2,3\n'
        meta = {'sha256':digest(a),'table_sha256':fingerprint(a)}
        verify(b'x,y\n2,3\n1,2\n',meta)
        with self.assertRaises(ValueError):
            verify(b'x,y\n1,0\n2,3\n',meta)

    def test_center_impute(self):
        np.testing.assert_array_equal(centered(np.array([1.,3.,8.,np.nan]), [True,True,False,False]),
                                      [-1,1,6,0])

    def test_orbit_search(self):
        rng = np.random.default_rng(42)
        t = np.linspace(-2,2,70)
        h = design(t,rng.uniform(-np.pi,np.pi,len(t)),rng.normal(size=len(t)))
        s = SimpleNamespace(h=h,time=t,ids=np.arange(len(t)))
        coeff = circular(rng, 1000)
        np.testing.assert_allclose(amplitude(coeff), 1, atol=2e-15)
        p = GRID[120]
        y = .2 + h @ np.arange(5) + orbit(t,h,p) @ coeff[0]
        scan = Search(s, True)
        power, found = scan.peak(y[None])
        np.testing.assert_allclose(power,[1.])
        self.assertAlmostEqual(found[0],p)
        for idx in [0,54,120,250,-1]:
            direct = fixed(s,np.zeros(5),y,GRID[idx],True)['power']
            self.assertAlmostEqual(direct,scan.scores(y[None])[0,idx],places=10)

    def test_rv_amplitude(self):
        t = np.linspace(2452300,2458100,350)
        name = np.arange(len(t))%3
        y = 13*np.cos(2*np.pi*t/128) + 12*name + (t-t.mean())*.003*(name+1)
        d = pd.DataFrame(dict(tauE=t, RV=y, instrument=name, eRV=1.))
        self.assertAlmostEqual(fit(d,128),13,places=8)


@unittest.skipUnless((WORK/'astro.csv').exists(), 'Run fetch.py first')
class EpochChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache(WORK)
        cls.s, cls.cov, cls.im = inputs(WORK)

    def test_selection_and_image_flags(self):
        s = self.s
        self.assertEqual((s.raw, len(s.ids), s.groups.max(), s.mask.sum()),(79,59,30,522))
        self.assertEqual(np.isfinite(self.im['mag'][s.mask]).sum(),521)
        self.assertTrue(np.all(self.im['sat_code'][s.mask] == 7))
        self.assertTrue((s.gate[s.mask]==4).all())
        self.assertTrue(np.all(np.diff(s.gaia)>0))

    def test_pilot(self):
        s = Epochs(WORK/'astro.csv',pilot=True)
        b,r,w,ys = s.reduce()
        self.assertAlmostEqual(b[4],273.9445,places=4)
        self.assertAlmostEqual(fixed(s,b,ys['median'],385.2)['amp_uas'],492.90619,places=4)
        self.assertAlmostEqual(fixed(s,b,ys['weighted'],385.2)['amp_uas'],289.45227,places=4)
        shift = .5*s.t**2 * (s.x[..., :2] @ [-.01687, .00837])
        legacy = ys['weighted']+(shift*w).sum(1)
        self.assertAlmostEqual(fixed(s,b,legacy,385.2)['amp_uas'],280.51713,places=4)
        np.testing.assert_allclose(w.sum(1),1.)

    def test_no_heldout_leakage(self):
        s = Epochs(WORK/'astro.csv')
        train = s.groups != 3
        b0, _, _, y0 = s.reduce(train)
        old = list(nested(s, train))
        s.y[~train] += 1.
        b1, _, _, y1 = s.reduce(train)
        np.testing.assert_array_equal(b0, b1)
        np.testing.assert_array_equal(y0['median'][train],y1['median'][train])
        for a,b in zip(old, nested(s, train)):
            self.assertEqual(a[:4], b[:4])
            np.testing.assert_allclose(b[-1]-a[-1],1.)

    def test_vectorized_reduction(self):
        s = self.s
        raw = s.y[s.mask][None]
        for method, y in s.reduce()[-1].items():
            np.testing.assert_allclose(reduce_many(s, raw, method)[0], y, atol=1.e-9)
            p = 385.2
            beta = .3*circular(np.random.default_rng(55),10)
            added = raw+beta @ orbit(s.t,s.x,p)[s.mask].T
            result = reduce_many(s, added, method)-y
            fitted = solve(np.c_[s.h,orbit(s.time,s.h,p)],result.T)[-4:].T
            np.testing.assert_allclose(fitted,beta,atol=1.e-5)


@unittest.skipUnless((ROOT/'results/search.tsv').exists(), 'Run run.py first')
class OutputChecks(unittest.TestCase):
    def test_heldout_summary(self):
        e = pd.read_csv(ROOT/'results/errors.tsv', sep='\t')
        cv = pd.read_csv(ROOT/'results/cv.tsv', sep='\t')
        for row in cv.itertuples():
            key = row.method+'_'+row.model
            self.assertAlmostEqual(np.sqrt(np.mean(e[key]**2)),row.rms_uas,places=5)

    def test_trial_totals(self):
        peaks = pd.read_csv(ROOT/'results/search.tsv',sep='\t')
        trials = pd.read_csv(ROOT/'results/trials.tsv.gz',sep='\t')
        d = pd.read_csv(ROOT/'results/recovery.tsv',sep='\t')
        self.assertEqual(len(d),80)
        self.assertEqual(len(trials),80*512)
        group = ['method','offset','injected_d','injected_uas']
        merged = trials.merge(peaks[['method','offset','threshold99']],on=['method','offset'],
                              validate='many_to_one')
        det = merged.power > merged.threshold99
        good = (merged.best_d/merged.injected_d - 1).abs() <= .02
        annual = (merged.best_d/365.25 - 1).abs() <= .02
        merged = merged.assign(above=det, recovered=det & good, annual_alias=det & annual & ~good)
        for col in ['above','recovered','annual_alias']:
            np.testing.assert_array_equal(merged.groupby(group)[col].sum(), d.set_index(group)[col].sort_index())


if __name__ == '__main__':
    unittest.main()
