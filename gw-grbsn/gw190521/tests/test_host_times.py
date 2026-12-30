"""Check the host-distance calculation in an independent distance convention."""
from pathlib import Path
import math
import sys
import unittest

from astropy.cosmology import Planck15
from scipy.optimize import brentq

P = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(P/'src'))
import binary_support
import host_times
import thermal
from phot import rows


class HostTimes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = list(host_times.samples())
        cls.delta = float(rows('contrasts.csv', P/'results')[0]['delta'])

    def test_ranges(self):
        self.assertEqual(len(self.grid), 144)
        maxima = {}
        for r in self.grid:
            key = (r['model'], r['convention'])
            maxima[key] = max(maxima.get(key, 0.), r['cap_ujy'])
        for k, a, b in [('PSPL', 5.638882, 9.727413),
                        ('FSPL', 6.351738, 10.957132),
                        ('USBL', 11.259293, 19.422962),
                        ('PSPL_pi_time', 7.776199, 13.414415),
                        ('FSPL_pi_time', 9.205349, 15.879784),
                        ('USBL_pi_time', 12.256543, 21.143280)]:
            for label, val in zip(host_times.CONVENTIONS, (a, b)):
                self.assertAlmostEqual(maxima[k, label], val, delta=1e-6)

    def test_lens_redshift(self):
        zs = thermal.Z
        ds = Planck15.angular_diameter_distance(zs).value
        for d in host_times.SEPARATIONS:
            def distance(z):
                return 1000 * Planck15.angular_diameter_distance_z1z2(z, zs).value - d
            zl = brentq(distance, zs-.01, zs)
            dl = Planck15.angular_diameter_distance(zl).value
            self.assertTrue(0 < zl < zs)
            for r in self.grid:
                if r['Dls_kpc'] != d or r['convention'] != 'proper_speed':
                    continue
                lens_length = r['speed_kms'] * 1e5 * r['tE_days'] * 86400. / (1.+zl)
                re = lens_length * ds/dl
                self.assertAlmostEqual(r['RE_source_cm']/re, 1., places=10)
                mass = r['M_Ds_over_Dl_solar'] * dl/ds
                self.assertAlmostEqual(thermal.radius(mass, d)*math.sqrt(ds/dl)/re, 1., places=10)

    def test_full_cgs_check(self):
        for r in self.grid:
            md = r['M_Ds_over_Dl_solar'] * r['Dls_kpc']
            f = thermal.maxF(r['Liso_erg_s'], md=md)
            if r['lens_bound'] == 'wide_disk':
                cap = binary_support.cap(r['rho_max'], r['Liso_erg_s'])
                f *= (cap['J_cap']/thermal.J(4/3))**.75
            if r['lens_bound'] == 'all_binary':
                j = float(rows('binary_integrals.csv', P/'results')[0]['J43_bound'])
                f *= (j/thermal.J(4/3))**.75
            self.assertAlmostEqual(f/r['cap_ujy'], 1., places=9)
            self.assertAlmostEqual(f*(r['min_speed_kms']/r['speed_kms'])**1.5, self.delta, places=7)
            self.assertAlmostEqual(f*(r['min_Liso_erg_s']/r['Liso_erg_s'])**.25, self.delta, places=7)

    def test_velocity_luminosity(self):
        for a, b in zip(self.grid, host_times.samples(speed=600., luminosity=1e47)):
            self.assertAlmostEqual(a['min_speed_kms']*10**(1/6)/b['min_speed_kms'], 1.)
            self.assertAlmostEqual(a['min_Liso_erg_s']/b['min_Liso_erg_s'], 64.)
            self.assertAlmostEqual(a['cap_ujy']*2**1.5/10**.25, b['cap_ujy'])

    def test_arguments(self):
        for v in [0., -1., math.inf, math.nan]:
            with self.assertRaises(ValueError):
                list(host_times.samples(speed=v))
            with self.assertRaises(ValueError):
                list(host_times.samples(luminosity=v))


if __name__ == '__main__':
    unittest.main()
