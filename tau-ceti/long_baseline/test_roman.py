"""Independent checks for the local Tau Ceti Roman CGI forecast tables."""
import unittest
import numpy as np
import pandas as pd

from roman_geometry import OUT as RUN, verify_inputs, band_albedo, MODES
from catalog import OUT as RESULTS

OUT = RUN if (RUN/'curves.tsv').exists() else RESULTS/'imaging'/'roman'


def read(name):
    return pd.read_csv(OUT / (name+'.tsv'), sep='\t')


@unittest.skipUnless((OUT/'summary.tsv').exists(), 'Run the local Roman forecast first')
class Roman(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.orbit = read('../nominal').iloc[0]
        cls.summary = read('summary').set_index('mode')
        cls.phot = read('bands').set_index('wavelength')

    @unittest.skipUnless((RUN/'inputs/1995low.tab').exists(), 'Fetch optional Roman inputs first')
    def test_inputs(self):
        self.assertEqual(verify_inputs(), 31)
        for wl in (575, 825):
            b = self.phot.loc[wl]
            self.assertAlmostEqual(b.Ag, band_albedo(wl), places=9)

    def test_photometry(self):
        for wl in (575, 825):
            b = self.phot.loc[wl]
            self.assertLess(abs(b.old_spectrum/b.Ag-1), .04)
            self.assertLess(max(abs(b.g5v/b.Ag-1), abs(b.k0v/b.Ag-1)), .02)
            full = b.Ag*(24622./(149597870.7*self.orbit.axis_au))**2
            np.testing.assert_allclose([full, full/np.pi], [b.full, b.quadrature], rtol=1.e-9)

    def test_geometry(self):
        o = self.orbit
        grid = read('grid')
        self.assertTrue(grid.rho_arcsec.between(o.rho_min, o.rho_max).all())
        np.testing.assert_allclose(grid.rho_arcsec,
                                   o.rho_max*np.sin(np.deg2rad(grid.phase_deg)), rtol=1.e-9)
        self.assertGreater(o.rho_min, max(m[2] for m in MODES.values()))
        f = read('field')
        self.assertTrue(f.geometric.between(0., 1.).all())
        self.assertTrue(f.gibbous_in_field.between(0., f.geometric).all())
        self.assertTrue((f.field_and_above_1e9 == 0.).all())
        self.assertTrue(f.in_field_p50.between(f.in_field_p10, f.in_field_p90).all())
        mid = f[(f.year == 2027.5) & (f['mode'] == 'WFB4_SPC')].iloc[0]
        self.assertAlmostEqual(mid.geometric, .626, places=3)
        self.assertAlmostEqual(mid.in_field_p50*1.e12, 2.165, places=3)

    def test_sensitivity(self):
        n = read('noise')
        self.assertEqual(len(n), 368)
        for time in (25, 100):
            total = n.variance_rate*(time*3600.) + (n.residual_rate*time*3600.)**2
            np.testing.assert_allclose(n['snr'+str(time)], n.signal*time*3600./np.sqrt(total),
                                       rtol=1.e-9)
        np.testing.assert_allclose(n.snr_ceiling, n.signal/n.residual_rate, rtol=1.e-9)
        np.testing.assert_allclose(n.sat_5sigma, 5*n.contrast/n.snr_ceiling, rtol=1.e-9)
        self.assertTrue(((n.snr25 < n.snr100) & (n.snr100 < n.snr_ceiling)).all())
        self.assertTrue((n.snr_ceiling < 5.).all())
        for mode, z in n.groupby('mode'):
            s = self.summary.loc[mode]
            self.assertGreater(s.min_sat_5sigma, s.upper_light_12_20)
            self.assertAlmostEqual(z.snr100.max(), s.max_snr100, places=9)
            self.assertAlmostEqual(z.snr_ceiling.max(), s.max_snr_ceiling, places=9)
            np.testing.assert_allclose(z.rho, self.orbit.rho_max*np.sin(np.deg2rad(z.phase_deg)),
                                       rtol=1.e-9)
            self.assertTrue((z.phase_deg < 90.).all())

    def test_calculator_curves(self):
        c = read('curves')
        self.assertEqual(len(c), 184)
        self.assertTrue((c.limit25 > c.limit100).all())
        self.assertTrue((c.limit100 > c.limit_floor).all())
        np.testing.assert_allclose(c[['check25','check100']], 5., atol=2.e-6, rtol=0.)
        for mode, bins in c.groupby('mode'):
            np.testing.assert_allclose(bins.hi.to_numpy()[:-1], bins.lo.to_numpy()[1:], atol=2.e-10)
            self.assertTrue((bins.hi > bins.lo).all())
            s = self.summary.loc[mode]
            np.testing.assert_allclose(bins.limit_floor.min(), s.min_sat_5sigma, rtol=1.e-9, atol=0.)
            n = read('noise')
            q = n[n['mode']==mode].iloc[::2]
            radius = np.sqrt(bins.limit100.to_numpy()/q.contrast.to_numpy())*24622/6371
            target = read('thresholds').set_index('mode').loc[mode,'radius_100h']
            self.assertAlmostEqual(radius.min(), target, places=4)

    def test_published_curves(self):
        c = read('reference_curves')
        long = c[c.curve.str.endswith('_long_opti')].set_index('wavelength')
        for mode in ('NFB1_HLC', 'WFB4_SPC'):
            s = self.summary.loc[mode]
            self.assertLess(abs(long.loc[s.wavelength,'min_5sigma']/s.min_sat_5sigma-1), .01)
        for _, z in read('star_check').groupby('mode'):
            np.testing.assert_allclose(z.sat_5sigma, z.sat_5sigma.iloc[0], rtol=1.e-9)
            self.assertLess(z.snr100.max(), 1.40)

    def test_thresholds(self):
        t = read('thresholds').set_index('mode')
        np.testing.assert_allclose(t.check_snr, 5., atol=.0002)
        self.assertTrue((t.radius_infinite < t.radius_100h).all())
        np.testing.assert_allclose(t.radius_infinite, self.summary.min_radius_earth, rtol=1.e-8)
        self.assertTrue(np.isnan(t.loc['WFB4_SPC','min_e_infinite']))
        self.assertTrue(np.isnan(t.loc['WFB4_SPC','pass_e_100h']))
        z = t[t.wl == 575]
        np.testing.assert_allclose(z.min_e_infinite, 1.-z.max_r_au_infinite/self.orbit.axis_au)
        np.testing.assert_allclose(z.pass_e_100h, 1.-z.pass_r_au_100h/self.orbit.axis_au)
        np.testing.assert_allclose(z.pass_snr, 5., atol=.0002)
        np.testing.assert_allclose(z.pass_rho_100h*self.orbit.distance_pc,
                                   z.pass_r_au_100h*np.sin(np.deg2rad(z.pass_phase_100h)))
        self.assertTrue((z.pass_e_100h > z.min_e_infinite).all())


if __name__ == '__main__':
    unittest.main()
