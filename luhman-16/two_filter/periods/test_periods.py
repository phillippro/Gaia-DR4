"""Private-input regression tests at endpoints, aliases and the reference period."""
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from foundation import (BENCH, GRID, KEEP, LANDMARKS, LL, OLD, PERIODS, SEARCH_GRID, TARGET,
                        Injection, geometry, noise, peak_list, sample, scale, search,
                        spectrum, targeted, wave, evaluate)
from model import survey


class TestRange(unittest.TestCase):
    def test_grid(self):
        self.assertEqual(len(PERIODS),1008)
        self.assertTrue(np.all(np.diff(PERIODS)>0.))
        self.assertTrue(set(OLD)<=set(LANDMARKS)<=set(PERIODS))
        self.assertEqual(len(SEARCH_GRID),960)
        self.assertTrue(set(SEARCH_GRID)<=set(PERIODS))
        self.assertAlmostEqual(PERIODS[0],10.)
        self.assertAlmostEqual(PERIODS[-1],400.)

    def test_release(self):
        for variant in ('joint','combined','clean'):
            d = sample(variant)
            y,_ = noise(d,'mixture',70,0,3)
            a = survey(d,y)
            s,p,b = search(d,y,TARGET)
            for x,key in zip((s,p,b),('states','peaks','audit')):
                assert_array_equal(x,a[key])
            assert_allclose(peak_list(p)[0],2*(s[:,3,LL]-s[:,0,LL]))

    def test_reused_null(self):
        periods = [10.,28.31,100.,182.625,TARGET,365.25,400.]
        for v in ('joint','combined','clean'):
            d = sample(v)
            y,_ = noise(d,'grouped',71,0,4)
            null = search(d,y,10.,0)[0][:,0]
            scored,_ = spectrum(d,y,null,periods)
            for i,period in enumerate(periods):
                r = search(d,y,period,0)
                assert_allclose(targeted(r[0]),scored[:,i],atol=1.e-7,rtol=0)

    def test_blind_independent(self):
        d = sample('joint')
        s,p,a = search(d,d['y'],10.)
        for days in (45.90605839,182.625,TARGET,365.25,400.):
            v,q,b = search(d,d['y'],days)
            assert_array_equal(q,p)
            assert_array_equal(v[:,[0,3]],s[:,[0,3]])
            for h in (0,1):
                scores = [evaluate(d,st,design=wave(d,h,days))[0][LL]
                          for st in (s[0,0],d['starts'][1])]
                assert_allclose(max(scores),v[0,h+1,LL],atol=1.e-5,rtol=0)

    def test_reinject(self):
        d = sample('joint')
        y,signs = noise(d,'grouped',72,0,5)
        g = geometry(72,0,5)
        for period in (10.,91.,365.25,400.):
            assert_allclose(scale(d['solution'],period)/scale(d['solution'],TARGET),
                            (period/TARGET)**(2/3))
            for h in (0,1):
                inj = Injection(d,g,signs,h,period)
                assert_allclose(inj.add(y,0.),y,atol=1.e-9)
                b = inj.add(y,.85/inj.alpha)
                s,p,a = search(d,b,period)
                self.assertGreater(np.median(targeted(s)[:,h]),15.)
                self.assertTrue(np.all(a[:,4]==2*KEEP))


if __name__=='__main__':
    unittest.main()
