"""Numerical and algebraic checks on Appendix A, independent of a lens solver."""
import cmath
import math
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import binary_bound as binary
import limit
import sector
from phot import RES, rows


class BinaryArea(unittest.TestCase):
    def test_coefficient_and_phase(self):
        # Deliberately use *all* three directions, both mass orders and unequal
        # distances, as well as points away from the determinant annulus.
        rng = np.random.default_rng(77013)
        for q in (1.e-6, .003, .3, 1., 3., 200., 1.e6):
            m,n,p,rr = binary.geometry(q, 1.123)
            self.assertLessEqual(np.sum(abs(rr[2:])**2), 1/24 + 1.e-14)
            z = (rng.normal(size=10000) + 1j*rng.normal(size=10000))
            S,Sp = binary.shear(z, 1.123, m, n)
            f, pole = binary.compare_sector(z, 1.123, m, n, S, Sp)
            self.assertTrue(np.all(f < pole))
            a, b = m**(1/3), n**(1/3)
            w0 = -b*z/(a*(z-1.123))
            phase = np.angle(w0**3) / 3
            w = abs(w0) * np.exp(1j*phase)
            B = b * w/w0
            M = abs(a/w+B*w)
            u = abs(np.sqrt(w) - 1/np.sqrt(w))
            P = abs(1+w+1/w)
            X, Y = abs(a/np.sqrt(w)-B*np.sqrt(w)), abs(a/np.sqrt(w)+B*np.sqrt(w))
            np.testing.assert_allclose(f, M**1.5/(2*u*P), rtol=1.e-10)
            np.testing.assert_allclose(pole-.75, abs(a+B)**2/(6*u*np.sqrt(M)),
                                       rtol=1.e-10, atol=1.e-13)
            x, y = abs(w)+1/abs(w)-2, 2*(1-np.cos(phase))
            np.testing.assert_allclose(P**2, (3+x-y)**2+x*y, rtol=1.e-11)
            np.testing.assert_allclose((u*P)**2, x*(3+x)**2+y*(3-y)**2, rtol=1.e-10, atol=1.e-13)
            self.assertTrue(np.all(M <= Y*np.sqrt(1+(x-y)/4)+u*X/2+1.e-10))
            active = f > .75
            self.assertTrue(np.all((5*x*(3+x)**2+9*y*(3-y)**2)[active] < 16))
            self.assertTrue(np.all((f-pole+.75)*P <= np.sqrt(M)*X+np.sqrt(y)/3+1.e-9))

    def test_touching_curves(self):
        # Each root of S'=0 corresponds to a topology boundary at
        # s=|a+B|^(3/2). Approach it from 16 complex directions.
        for q in (1.e-4, .012, .4, 1., 17., 450.):
            m,n,_,_ = binary.geometry(q, 1.)
            for j in range(3):
                a = m**(1/3)
                B = n**(1/3)*cmath.exp(2j*math.pi*j/3)
                s = abs(a+B)**1.5
                pole = s*a/(a+B)
                z = pole + (s*1.e-6)*np.exp(1j*np.arange(16)*math.pi/8)
                S,Sp = binary.shear(z, s, m, n)
                self.assertLess(max(abs(1.-abs(S)**2)), 1.e-7)
                f, upper = binary.compare_sector(z, s, m, n, S, Sp)
                self.assertTrue(np.all(f <= upper))
                self.assertTrue(np.all(f/upper > .998))

    def test_rearrangement(self):
        # Integrate the rearranged inverse square directly and solve for
        # its area, without using Jensen's inequality or the quadratic.
        for t in (.001, .03, .125, .20, .5):
            exact = 4*quad(lambda x: 2*math.pi/x**2, math.sqrt(1-t), math.sqrt(1+t))[0]
            v = (math.pi/24)**.5/(1-t)**.25
            def inverse(A):
                return quad(lambda u: 2*u**3/(v+.75*u)**2, 0., math.sqrt(A))[0]
            root = brentq(lambda A: inverse(A)-exact, 0., 100.)
            cap = sector.scaled_area(t)*t**.5
            self.assertLess(root, cap)
            self.assertAlmostEqual(cap/(v+.6*math.sqrt(cap)), math.sqrt(2*exact), places=10)

    def test_directed_rounding(self):
        cap = sector.moment_bound()
        self.assertLess(cap, float(sector.certify()))
        self.assertLess(float(sector.certify()), 33.45)
        self.assertLess(sector.moment_bound(n=2*sector.N), cap)
        h = sector.H
        integral = quad(lambda u: 2*sector.scaled_area(u**6), 0., h**(1/6),
                        epsabs=1.e-12, epsrel=1.e-12)[0]
        exact = 5**(1/3)*(2*math.pi/h**(1/3) + integral)
        self.assertLess(exact, cap)
        self.assertLess(cap-exact, .056)
        self.assertLess(cap, binary.residue_bound())
        with self.assertRaises(ValueError):
            sector.scaled_area(1.)
        with self.assertRaises(ValueError):
            sector.moment_bound(n=0)

    def test_areas_and_standard_library(self):
        values = rows('binary_integrals.csv', RES)
        self.assertEqual(len(values), 7)
        self.assertEqual(sum(int(v['evaluated']) for v in values), 1160511)
        for v in values:
            self.assertLess(float(v['area']), float(v['sector_area_bound']))
            # The stored residue area uses the ACTUAL q. Compare like
            # universal bounds here, as a known q tightens either argument.
            self.assertLess(float(v['sector_area_bound']), binary.area_bound(float(v['t'])))
            self.assertLess(float(v['J43_bound']), float(v['residue_J43_bound']))
            self.assertLess(float(v['max_sector_ratio']), 1.)
            self.assertLess(abs(float(v['sector_relative_error'])), .00112)
        result = limit.binary_caps(limit.calculate(37.87))['all_mass_ratios_and_separations']
        self.assertAlmostEqual(result['moment_bound'], sector.moment_bound(), places=11)
        self.assertLess(result['bound_over_observed'], .5)
        self.assertGreater(result['required_Liso_erg_s'], 1.85e49)


if __name__ == '__main__':
    unittest.main()
