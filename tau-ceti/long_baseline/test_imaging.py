"""Numerical, orbital sign and unit checks for conditional imaging forecasts."""
import unittest
import numpy as np
import pandas as pd
import imaging as im
import imaging_geometry as geom


class ImagingPhysics(unittest.TestCase):
    def test_radius_mass_inverse(self):
        for period in (12., 16., 20.):
            for mass in (1., 10., 100., 318.):
                a = im.reflex_au(period, mass)
                self.assertAlmostEqual(im.mass_for_reflex(period, a), mass, places=9)

    def test_phase_and_projection(self):
        # At +P/4 from the receding RV maximum, the star is farthest
        # from the observer. Its companion is between observer and star.
        t = im.EPOCH + np.arange(5)*4.
        x, y, mu = im.position(t, 16., 0., 0., 0., 1.6)
        np.testing.assert_allclose(x, [-1.6, 0., 1.6, 0., -1.6], atol=1.e-12)
        np.testing.assert_allclose(y, 0.)
        np.testing.assert_allclose(mu, [0., -1., 0., 1., 0.], atol=1.e-12)
        np.testing.assert_allclose(im.lambert(mu), [1./np.pi, 0., 1./np.pi, 1., 1./np.pi],
                                   atol=1.e-12)

    def test_basis_matches_projected_orbit_and_rv(self):
        rng = np.random.default_rng(1602)
        u, node, phase = rng.uniform(-1., 1., (3, 100))
        t = rng.uniform(1988., 2050., 100)
        p = rng.uniform(10., 20., 100)
        theta = 1.5
        x, y, mu = im.position(t, p, u, node, phase, theta)
        np.testing.assert_allclose((x*x+y*y)/theta**2+mu**2, 1.)
        b = im.sky_rv_basis(u, node, phase)
        ang = im.TAU*(t-im.EPOCH)/p
        c, s = np.cos(ang), np.sin(ang)
        np.testing.assert_allclose(-x/theta, c*b[:, 0]+s*b[:, 2], atol=1.e-13)
        np.testing.assert_allclose(-y/theta, c*b[:, 1]+s*b[:, 3], atol=1.e-13)
        dt = 1.e-5
        m1 = im.position(t-dt, p, u, node, phase, theta)[-1]
        m2 = im.position(t+dt, p, u, node, phase, theta)[-1]
        # -mu is the stellar LOS displacement per unit reflex radius.
        np.testing.assert_allclose(-(m2-m1)*p/(2.*dt*im.TAU), c*b[:, 4]+s*b[:, 5],
                                   atol=4.e-8)

    def test_analytic_versus_phase_integration(self):
        mu = (np.arange(200000)+.5)/100000.-1.
        theta = 1.61
        rho = theta*np.sqrt(1.-mu**2)
        cf = 3.4e-10
        for inner, outer, floor in [(.1, 1.44, 1.e-10), (.1, 2., 1.e-10),
                                     (0., 2., 0.), (1.7, 2., 0.), (.15, 1.3, 1.e-8),
                                     (.3, 1.6, 5.e-12)]:
            inside = (rho >= inner) & (rho <= outer)
            above = cf*im.lambert(mu) >= floor
            expected = inside.mean(), (inside & above).mean()
            np.testing.assert_allclose(im.accessible(theta, cf, inner, outer, floor),
                                       expected, atol=1.1e-5)

    def test_blackbody_independent_reference(self):
        # Rayleigh-Jeans limit at a very long wavelength for a known solid angle.
        lam = 1.e6
        kelvin = 5000.
        radius = im.RSTAR
        flux = im.bb_ujy(lam, kelvin, radius, 1.)
        expect = 2.*1.380649e-23*kelvin*np.pi*(radius/im.PC_M)**2*1.e32
        self.assertAlmostEqual(flux/expect, 1., places=5)
        self.assertAlmostEqual(im.bb_ujy(15.5, 120., im.RN*im.RE, 3.65118277), .700013, places=5)
        self.assertAlmostEqual(im.reflected(0., 5.88593242), 1.100114e-10, delta=1.e-16)

    def test_gaia_bound_in_either_orientation(self):
        rng = np.random.default_rng(8102)
        for j in (0, 1, 2, 3):
            G = rng.normal(size=(2, 4))
            node, phi = rng.uniform(0., 2.*np.pi, (2, 10000))
            for u in (.2, -.9, .99, -.999, 1.):
                coef = im.sky_rv_basis(np.full_like(node, u), node, phi)[:, :4]
                amp = np.linalg.norm(coef @ G.T, axis=1)
                self.assertGreaterEqual(min(amp)+1.e-12, geom.gaia_lower_bound(G, 1., abs(u)))

    def test_log_period_weighting(self):
        grid = (np.arange(100000)+.5)/100000
        p = im.PERIODS[im.trial_indices(grid)]
        self.assertGreaterEqual(min(p), 12.)
        self.assertLessEqual(max(p), 20.)
        # A discrete grid need not have the exact mean of the continuous prior.
        # Check the integrated probability through every geometric bin edge.
        fitted = im.PERIODS[(im.PERIODS >= 12.) & (im.PERIODS <= 20.)]
        edges = np.sqrt(fitted[:-1]*fitted[1:])
        expected = np.log(edges/12.)/np.log(20./12.)
        np.testing.assert_allclose(np.searchsorted(p, edges)/len(grid), expected,
                                   rtol=0., atol=.5/len(grid)+1.e-14)


@unittest.skipUnless((im.RV/'spectrum.tsv').exists() and (im.RV/'joint.tsv').exists(),
                     'Requires local joint search')
class LocalOrbit(unittest.TestCase):
    def test_joint_release(self):
        d = im.RV
        table = lambda key: pd.read_csv(d/(key+'.tsv'), sep='\t')
        best = table('joint').set_index('case').loc['field']
        self.assertEqual(table('joint_null').exceeds.sum(), best.grid_count)
        self.assertAlmostEqual(best.grid_p, (1.+best.grid_count)/(1.+best.n))
        self.assertLess(abs(table('inputs').ll_error).max(), 1.e-5)
        q = table('joint_spectra')
        self.assertTrue((q.coherent_gain<=q.independent_cap+1.e-8).all())
        self.assertAlmostEqual(q[q['case']=='field'].coherent_gain.max(),best.grid_gain)

    def test_gain_from_sample_likelihood(self):
        ref = im.nominal()
        args = im.read_inputs()
        j = np.array([np.argmin(abs(im.PERIODS-ref['years']))])
        m, u, node, phi = [np.array([ref[k]]) for k in
                           ('mass_earth', 'cos_i', 'node_from_east_rad', 'phase_rad')]
        self.assertAlmostEqual(2.*im.likelihood(*args, j, m, u, node, phi)[0],
                               ref['gain'], places=8)
        self.assertAlmostEqual(im.likelihood(*args, j, m*0., u, node, phi)[0], 0., places=8)
        self.assertAlmostEqual(ref['rho_min'], 1.514843, places=6)
        self.assertAlmostEqual(ref['inclination_deg'], 160.)

    def test_force_rv(self):
        ref = im.nominal()
        x = geom.fixed_velocity(ref, n=32)
        k = im.TAU*im.AU*1000*im.reflex_au(x['p'], x['mass'])*np.sqrt(1.-x['u']**2)/x['p']
        np.testing.assert_allclose(k, ref['K_mps'], atol=1.e-10)
        self.assertAlmostEqual(x['w'].sum(), 1.)

    def test_revisits(self):
        rows = geom.repeat_visits(im.nominal())
        self.assertEqual(len(rows), 12)
        for row in rows:
            self.assertLess(abs(row['single_exact'] - row['single_sim']), .001)
            for key in ('any_0_2', 'any_0_4'):
                self.assertLessEqual(row['single_sim'], row[key])
                self.assertLessEqual(row[key], row['any_0_2_4'])
            self.assertLessEqual(row['any_0_2_4'], row['any_0_2_4_6'])

    def test_independent_scramble(self):
        path = im.DEST/'sensitivity.tsv'
        if not path.is_file():
            path = im.OUT/'imaging/sensitivity.tsv'
        t = pd.read_csv(path, sep='\t')
        x = t[t['case']=='default'].iloc[:, 2:].to_numpy()
        y = t[t['case']=='new_scramble'].iloc[:, 2:].to_numpy()
        self.assertEqual(len(x), len(im.KEY_YEARS))
        self.assertTrue(np.all((x >= 0.) & (x <= 1.+1.e-12)))
        self.assertLess(np.max(abs(x-y)), .01)


if __name__ == '__main__':
    unittest.main()
