import math
import unittest
import pandas as pd
from incidence import incidence, upper


class RareEvents(unittest.TestCase):
    def test_none_or_all(self):
        for n in [1,24,96]:
            self.assertAlmostEqual((1-upper(0,n))**n,.05)
            self.assertEqual(upper(n,n),1)
        self.assertRaises(ValueError,upper,0,0)
        self.assertRaises(ValueError,upper,13,12)

    def test_exact_upper_tail(self):
        self.assertAlmostEqual(upper(1,2),math.sqrt(.95))
        for n in [24,96]:
            x=[upper(k,n) for k in range(n+1)]
            self.assertTrue(all(a<b for a,b in zip(x,x[1:])))
            self.assertAlmostEqual(x[-2]**n,.95)

    def test_whole_draw_with_missing_phases(self):
        d=pd.DataFrame(dict(id=[1]*4+[2]*4+[3]*4,phase=list(range(4))*3,
                            x=[1,None,1,0]+[None,0,0,0]+[0,0,0,0]))
        r=incidence(d.sample(frac=1,random_state=1),'x')
        self.assertEqual((r['yes'],r['unknown'],r['no'],r['draws']),(1,1,1,3))
        self.assertAlmostEqual(r['upper95'],upper(2,3))
        with self.assertRaises(AssertionError):
            incidence(pd.concat([d,d]),'x')
