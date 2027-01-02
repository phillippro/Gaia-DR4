"""Short compute-node test of the production injection wrapper."""
import unittest
import numpy as np
from foundation import (BENCH, GRID, Injection, LAWS, TARGET, geometry, noise, peak_list,
                        sample, scale, search, targeted)
from inject_range import BLOCK, masses, period_id, specs, survey_block, validate


class TestInjections(unittest.TestCase):
    def test_tasks(self):
        for grid in GRID:
            a,b = [list(specs('joint','circular',grid,(i,2))) for i in range(2)]
            self.assertFalse(set(a)&set(b))
            self.assertEqual(set(a+b),set(specs('joint','circular',grid)))
        self.assertEqual(len(list(specs('joint','circular','dense'))),988*4*800//BLOCK)
        self.assertEqual(len(list(specs('clean','circular','dense'))),0)

    def test_signals(self):
        for variant in ('joint','combined','clean'):
            d = sample(variant)
            for h,law in enumerate(LAWS):
                for period in (10.,TARGET,400.):
                    alpha = scale(d['solution'],period)[h]
                    m = masses(alpha)
                    self.assertTrue(np.all(np.diff(m)>0))
                    self.assertEqual(int((m==BENCH).sum()),1)
                    pack = survey_block(d,101,0,law,h,period,m,n=2)
                    x,diag,z = validate(pack,m,2)
                    self.assertTrue(np.all(diag[:,1:5]<=2))
                    y,signs = noise(d,law,101,0,2)
                    q = Injection(d,geometry(101,0,2),signs,h,period)
                    s,p,a = search(d,q.add(y,BENCH),period)
                    k = np.where(m==BENCH)[0][0]
                    np.testing.assert_array_equal(x[k,:,:2],targeted(s))
                    score,host,days,rank = peak_list(p)
                    np.testing.assert_array_equal(x[k,:,2:6],np.column_stack((score,days,host,rank)))
                    np.testing.assert_allclose(z[k,1,3:],np.sqrt(s[:,1+h,25:31]).mean(axis=0))


if __name__=='__main__':
    unittest.main()
