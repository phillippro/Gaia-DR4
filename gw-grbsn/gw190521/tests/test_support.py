"""Independent geometric checks on the compact, near-equal wide binary bound."""
from pathlib import Path
import sys,unittest
import numpy as np
from scipy.integrate import quad
P=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P/'src'))
from phot import rows,RES
import binary_support as bs

class CompactBinary(unittest.TestCase):
    def test_guarantees(self):
        v=bs.certify()
        self.assertLess(v['max_source_offset'],.5)
        self.assertGreater(v['min_radial_projection_slope'],bs.RADIAL)
        self.assertGreater(v['min_jacobian_slope'],bs.SLOPE)
        self.assertGreater(v['min_opposite_ray_distance'],2*bs.MAX_RHO)
        self.assertLess(v['max_angle_over_pi'],bs.ANGLE/np.pi)
        for r in [-1.,0.,.003001]:
            with self.assertRaises(ValueError):bs.cap(r)
    def test_radial_derivatives(self):
        # Numerical differences of the real lens equation, independent of
        # the complex-shear calculations and of the disk integrations.
        rng=np.random.default_rng(9113)
        n=80000
        q=rng.uniform(.94,1,n)
        s=rng.uniform(2.45,2.57,n)
        m=np.where(rng.random(n)<.5,q,1.)/(1+q)
        theta=rng.uniform(0,2*np.pi,n)
        u=np.exp(1j*theta)
        r=rng.uniform(.60,.84,n)
        z=r*u
        def y(x):
            return x-m*x/abs(x)**2-(1-m)*(x-s)/abs(x-s)**2
        h=1e-5
        def jac(x):
            dx=(y(x+h)-y(x-h))/(2*h)
            dy=(y(x+1j*h)-y(x-1j*h))/(2*h)
            return np.imag(dx.conjugate()*dy)
        inside=abs(jac(z))<bs.T
        self.assertGreater(inside.sum(),4000)
        self.assertGreater(r[inside].min(),.62)
        self.assertLess(r[inside].max(),bs.R)
        self.assertLess(abs(y(z)[inside]).max(),.5)
        proj=np.real((y(z+h*u)-y(z-h*u))*u.conjugate())/(2*h)
        self.assertGreater(proj[r<=bs.R].min(),bs.RADIAL)
        slopes=(jac(z+h*u)-jac(z-h*u))/(2*h)
        self.assertGreater(slopes[inside].min(),bs.SLOPE)
        opposite=-u*rng.uniform(.62,bs.R,n)
        d=abs(np.imag((y(z)-y(opposite))*u.conjugate()))
        angular=(abs(np.sin(theta))>=.1)&(abs(np.cos(theta))>=.1)
        self.assertGreater(d[inside&angular].min(),.006)

    def test_integral_and_units(self):
        from limit import calculate,binary_caps
        low=binary_caps(calculate(1.))['all_mass_ratios_and_separations']
        self.assertAlmostEqual(low['flux_bound_ujy'],18.2432936356,places=8)
        for r,expected in [(bs.CENTRAL,6.433482),(bs.HI,18.737663)]:
            d=bs.cap(r)
            width=2*r/bs.RADIAL
            # With fixed length the largest radial integral is centered at D=0.
            trial=2*quad(lambda u:(u*bs.SLOPE)**(-1/3),0,width/2,epsabs=1.e-14)[0]
            self.assertAlmostEqual(d['near'],trial*bs.ANGLE*bs.R,places=12)
            reference=calculate(1.,mass_solar=26.6)
            flux=reference['flux_bound_ujy']*(d['J_cap']/reference['J_4_3'])**.75
            self.assertAlmostEqual(d['thermal_ujy'],flux,places=8)
            mini=binary_caps(reference,r)['compact_source_wide_binary']
            self.assertAlmostEqual(mini['flux_bound_ujy'],flux,places=10)
            self.assertAlmostEqual(d['thermal_ujy'],expected,places=5)
            self.assertGreater(d['thermal_ujy'],d['uniform_excess_ujy'])
        caps=[bs.cap(float(r))['thermal_ujy'] for r in np.geomspace(1.e-6,.003,100)]
        self.assertTrue((np.diff(caps)>0.).all())
    def test_maps(self):
        data=rows('binary_support_numerics.csv',RES)
        self.assertEqual(len(data),64)
        self.assertEqual(len(rows('binary_support_checks.csv')),256)
        # These are noisy caustic quadratures. Verify scale and coordinate
        # convention independently of the inequalities proved for all paths.
        diff=np.abs([float(r['mean_relative']) for r in data])
        self.assertLess(np.median(diff),.04)
        self.assertLess(np.max(diff),.20)
        for r,c in zip(data,bs.centers()):
            self.assertAlmostEqual(float(r['rho']),c['rho'],places=10)
            self.assertAlmostEqual(float(r['x']),c['x'],places=9)
            self.assertGreater(float(r['A_contour']),1.)
            self.assertTrue(0.<float(r['uniform_ratio'])<1.)
            self.assertTrue(0.<float(r['J_ratio'])<1.)

if __name__=='__main__':unittest.main()
