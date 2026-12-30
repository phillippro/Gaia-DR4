"""Independent quadrature and geometric checks for a disk behind a point mass."""
import math
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import betainc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from limit import calculate, point_disk


def integrate(radius, offset=0.):
    """Azimuthal coverage of a translated disk in polar coordinates about the lens.

    Use u=v**3 to regularize the integrable center. Evaluate u*K without
    subtracting nearly equal values in the large-u tail.
    """
    end = (radius+offset)**(1/3)
    split = abs(radius-offset)**(1/3)
    def value(v):
        u = v**3
        root = math.hypot(u,2.)
        factor = 4/(root*(u*u+2+u*root))
        if offset == 0 or u+offset <= radius:
            angle = 2*math.pi
        elif u+radius <= offset or u >= radius+offset:
            return 0.
        else:
            z = (u*u+offset*offset-radius*radius)/(2*u*offset)
            angle = 2*math.acos(min(1., max(-1., z)))
        return 3*angle*v*factor**(4/3)
    return quad(value, 0., end, points=[split], epsabs=1.e-14, epsrel=1.e-11, limit=300)[0]


class PointDisk(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = calculate(37.87380523852, .12)

    def test_moment(self):
        for r in np.geomspace(1.e-6, 100., 65):
            fit = point_disk(self.p, r)['moment_bound']
            ref = integrate(r)
            self.assertLess(abs(fit/ref-1), 1e-11)
            exact = betainc(2/3,5/6,-math.expm1(-4*math.asinh(r/2)))
            self.assertAlmostEqual(fit/self.p['J_4_3'], exact, delta=5e-13)

    def test_translation(self):
        for r in [.01, .03, .05, .5, 2.]:
            cap = point_disk(self.p, r)['moment_bound']
            off = [integrate(r,r*t) for t in [.1, .5, 1., 1.5, 3.]]
            self.assertTrue(all(0 < b < a for a,b in zip([cap]+off,off)))

    def test_finite_source(self):
        for rho, flux in [(.01, .80578497339), (.03, 1.38457227189), (.05, 1.77331708050)]:
            result = point_disk(self.p, rho)
            self.assertAlmostEqual(result['flux_bound_ujy'], flux, places=9)
            self.assertLess(result['flux_bound_ujy'], self.p['flux_bound_ujy'])
            self.assertLess(result['moment_bound'], 3*math.pi*rho**(2/3))

    def test_radii(self):
        for bad in [0., -1., float('nan'), float('inf')]:
            with self.assertRaises(ValueError):
                point_disk(self.p, bad)
        self.assertEqual(point_disk(self.p,1e6)['moment_bound'], self.p['J_4_3'])
        self.assertAlmostEqual(point_disk(self.p, 1e-12)['moment_bound']/(3*math.pi*1.e-8),
                               1., places=10)


if __name__ == '__main__':
    unittest.main()
