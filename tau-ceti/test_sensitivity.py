"""Offline numerical regression. This uses no observations."""
import unittest
from sensitivity import analyze, np, pd

class TestSensitivity(unittest.TestCase):
    def test_known_axis(self):
        rng=np.random.default_rng(3)
        t=np.sort(rng.uniform(-2.5,2.5,59))
        s=rng.uniform(0,6,59)
        p=rng.normal(size=59)
        y=.4*np.sin(s)*np.cos(2*np.pi*t*365.25/385.2)+p
        a=analyze(pd.DataFrame(dict(time=t,angle=s,parallax_factor_al=p,r=y,weighted=y)))
        self.assertTrue(np.allclose(a[a.days==385.2].amplitude_uas,400))

if __name__=='__main__':
    unittest.main()
