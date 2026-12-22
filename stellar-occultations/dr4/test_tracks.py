"""Offline tests for the Gaia DR4 SSO track and cone-search stages."""
import unittest
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np
from build_tracks import fit, starts
from pair_stars import query


class TrackTest(unittest.TestCase):
    def setUp(self):
        # One non-asteroid, then two valid and one too-short asteroid transits.
        times = np.tile(np.arange(-10., 15., 5.), 4)
        source = np.repeat([-16, -12], [5, 15])
        transit = np.repeat([11, 12, 13, 14], 5)
        zeros = np.zeros_like(times)
        self.d = dict(source_id=source, transit_id=transit, epoch=2200+times/86400,
                      ra=(times*10/3.6e6)%360, dec=times*3/3.6e6,
                      fov=zeros, g_mag=zeros+16., position_angle_scan=zeros+45.,
                      ra_orbit_residual=times*2, dec_orbit_residual=zeros,
                      al_orbit_residual=times*2, ac_orbit_residual=zeros,
                      obs_rejected_by_fit=zeros.astype(bool),
                      x_gaia=zeros+1., y_gaia=zeros, z_gaia=zeros)
        self.d['obs_rejected_by_fit'][-1] = True
        self.s = dict(source_id=np.array([-16,-12]), type=np.array([4,3]),
                      number_mp=np.array([0,205]))

    def test_motion_and_filters(self):
        t, st = fit(self.d, self.s)
        self.assertEqual(st['asteroid_transits'], 3)
        self.assertEqual(st['usable'], 2)
        self.assertEqual(st['usable_ccds'], 10)
        np.testing.assert_array_equal(t['transit_id'], [12,13])
        np.testing.assert_allclose(t['vx'],8.,atol=1e-6)
        np.testing.assert_allclose(t['vy'],3.,atol=1e-6)
        np.testing.assert_allclose(t['raw_vx'],10.,atol=1e-6)
        np.testing.assert_allclose((t['ra']+180)%360-180,0.,atol=1e-9)

    def test_duplicate_epoch(self):
        self.d['epoch'][1] = self.d['epoch'][0]
        with self.assertRaises(ValueError):
            starts(self.d)

    @patch('pair_stars.requests.post')
    def test_out_of_bounds_index(self, post):
        raw = b'idx,star,ra,dec,pmra,pmdec,parallax,g,era,edec,epma,epmd,eplx,u\n2,123,1,2,3,4,5,6,7,8,9,10,11,12\n'
        post.return_value = SimpleNamespace(ok=True,content=raw,text=raw.decode())
        with self.assertRaises(ValueError):
            query(np.array([0]),np.array([1.]),np.array([2.]))


if __name__ == '__main__':
    unittest.main()
