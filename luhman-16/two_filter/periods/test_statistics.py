"""Small deterministic tests of the inversion, calibration and censoring rules."""
import unittest
import numpy as np
from scipy.stats import beta, binom
from foundation import BENCH, LAWS, MIN_POWER, PERIODS, crossing
import curves
import inject_range as sim
import references as ref
import challenge


class TestStatistics(unittest.TestCase):
    def test_last_crossing_and_limits(self):
        x = np.array([[.9,.97,.93,.97],[.96,.97,.98,.99],[.94,.96,.96,.90]])
        out = crossing([1,2,3,4],x,.95)
        np.testing.assert_allclose(out,[3.5,-np.inf,np.inf])
        self.assertEqual(curves.stable_index([True,False,True,False]),3)
        self.assertEqual(curves.stable_index([False,False]),0)
        self.assertEqual(curves.stable_index([True,True]),2)

    def test_ties_and_floor(self):
        a = np.repeat(np.arange(3.)[:,None],20,axis=1)
        z = curves.invert([1,2,3],a,np.array([-10.,0.,1.,2.]),0.)
        np.testing.assert_allclose(z,[1.95,1.95,2.95,np.inf])

    def test_bonferroni(self):
        self.assertEqual(ref.N_FLOORS,2228)
        self.assertEqual(ref.N_MASS,229600)
        self.assertAlmostEqual(ref.FLOOR_ALPHA*ref.N_FLOORS+ref.MASS_ALPHA*ref.N_MASS,.05)
        for n,k in [(800,11),(2000,53)]:
            self.assertEqual(ref.largest_weak(n),k)
            self.assertLess(beta.isf(ref.MASS_ALPHA,k+1,n-k),.05)
            self.assertGreaterEqual(beta.isf(ref.MASS_ALPHA,k+2,n-k-1),.05)
        for n in (6000,8000,20000):
            j = ref.floor_rank(n)
            self.assertLessEqual(binom.sf(j-1,n,MIN_POWER),ref.FLOOR_ALPHA)
            self.assertGreater(binom.sf(j-2,n,MIN_POWER),ref.FLOOR_ALPHA)

    def test_recovery(self):
        cuts = dict(reference=2.,cut99=3.,guard_ref=2.4)
        x = np.array([[[1.,2.,3.,100.,1.,2.,3.],[2.,1.,3.1,100.,0.,1.,3.1],
                       [2.1,0.,3.1,300.,1.,1.,3.1],[0.,3.,3.1,100.,1.,1.,3.1]]])
        f,q = curves.flagsets(x,1,100.,1800.,cuts,cuts)
        np.testing.assert_array_equal(f['target_over'],[[0,0,1,1]])
        np.testing.assert_array_equal(f['recovered'],[[0,0,0,1]])
        np.testing.assert_array_equal(f['alias'],[[0,0,1,0]])
        np.testing.assert_array_equal(f['wrong_host'],[[0,1,0,0]])
        np.testing.assert_array_equal(q['recovery']>3.,f['recovered'])

    def test_validation_streams(self):
        tags = [('joint','circular',False),('joint','eccentric',False),
                ('clean','circular',False),('joint','circular',True)]
        ids = {challenge.stage(v,layer,i,mid) for v,layer,mid in tags for i in (0,1,1007)}
        self.assertEqual(len(ids),12)
        self.assertTrue(ids.isdisjoint(sim.STAGES.values()))

    def test_exact_mass_in_grid(self):
        for alpha in (.42,1.,3.21,5.2,.5/BENCH):
            m = sim.masses(alpha)
            self.assertEqual(int((m==BENCH).sum()),1)
            self.assertTrue(np.all(np.diff(m)>0.))
            self.assertLessEqual(len(m),len(sim.ANGLES)+1)


if __name__=='__main__':
    unittest.main()
