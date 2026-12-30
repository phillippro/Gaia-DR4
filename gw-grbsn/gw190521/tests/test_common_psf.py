"""Empirical common-PSF checks, including an asymmetric, constant source."""
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.signal import convolve2d

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import common_psf as cp
from phot import RES, rows


class EmpiricalImages(unittest.TestCase):
    def test_plane_and_shifts(self):
        y,x = np.mgrid[:34,:33]
        pos = np.array([[9.35,11.2],[21.63,19.05]])
        images, offs = cp.stamps(300.+.3*x-.997*y, pos)
        np.testing.assert_allclose(images, 0., atol=5.e-12)
        np.testing.assert_allclose(offs, [[.35,.2],[-.37,.05]])
        a = np.zeros((1,15,15))
        b = np.zeros_like(a)
        a[0,6:9,5:10]=np.arange(15).reshape((3,5))
        b[0,7,7:9]=[2.,1.]
        manual = convolve2d(a[0], b[0], mode='full')
        matched = cp.convolve(a,b)
        np.testing.assert_allclose(matched[0],manual,atol=1.e-13)
        dx, dy = offs.sum(axis=0)
        y, x = np.indices(manual.shape)
        direct = np.sum(manual*np.exp(-((x-14-dx)**2+(y-14-dy)**2)/(2*1.6**2)))
        self.assertAlmostEqual(cp.project(matched,offs.sum(axis=0,keepdims=True),1.6)[0],
                               direct, places=10)

    def test_constant_galaxy(self):
        rng = np.random.default_rng(3228)
        host = rng.uniform(0., 3., (5,5))
        host[1,0] += 37.
        def frame(point, gain, star):
            psf = np.zeros((15,15))
            shape = rng.uniform(.1, 1., (5,5))
            psf[5:10,5:10] = gain*shape/shape.sum()
            scene = convolve2d(psf, host, mode='same')+point*psf
            return dict(data=np.stack([scene,star*psf,psf,psf]), offset=np.zeros((4,2)),
                        expected=star)
        # Physical source fluxes are the same for both stars. Flux scales
        # and PSFs vary substantially to stress cancellation of the galaxy.
        for step in (0.,5.54,37.87,-12.):
            p = frame(100.+step, 1.9, 112.)
            r = frame(100., 6.4, 119.)
            for i in (2,3):
                result = cp.difference(p,r,i)
                np.testing.assert_allclose(result[:,0], step, atol=1.e-10)
                np.testing.assert_allclose(result[:,1], 0., atol=1.e-10)

    def test_pair_weights(self):
        allpairs = rows('common_psf_pairs.csv', cp.OUT)
        summary = rows('common_psf.csv', cp.OUT)
        weights = {r['id']:float(r['weight']) for r in rows('weights.csv',RES) if r['band']=='r'}
        self.assertEqual(len(allpairs), 118*6)
        self.assertEqual(len(summary), 9)
        for row in summary:
            stars = cp.ANCHORS if row['anchor']=='mean' else (row['anchor'],)
            pairs = [r for r in allpairs if r['anchor'] in stars and r['width']==row['width']]
            self.assertEqual(len(pairs), 118*len(stars))
            w = np.array([float(r['weight']) for r in pairs])/len(stars)
            self.assertAlmostEqual(w.sum(),1.,places=10)
            for key,expected in weights.items():
                marginal = sum(x for r,x in zip(pairs,w) if key in [r['peak'],r['reference']])
                self.assertAlmostEqual(marginal,abs(expected),places=10)
            for k in ('target_ujy','check_ujy'):
                self.assertAlmostEqual(w@np.array([float(r[k]) for r in pairs]),
                                       float(row[k]),places=8)
        self.assertLess(max(float(x['wcs_difference']) for x in allpairs),.000629)
        v = next(r for r in summary if r['anchor']=='mean' and r['width']=='1.6')
        self.assertAlmostEqual(float(v['target_ujy']),33.433222,places=5)
        self.assertAlmostEqual(float(v['corrected_ujy']),30.341765,places=5)

    def test_sky(self):
        coords = cp.blank_sky()
        sky = rows('common_psf_sky.csv',cp.OUT)
        self.assertEqual(len(sky), 9*88)
        self.assertEqual(len(coords), 88)
        for row in rows('common_psf.csv', cp.OUT):
            a = [r for r in sky if (row['anchor'],row['width'])==(r['anchor'],r['width'])]
            np.testing.assert_allclose(np.array([[float(r['ra']), float(r['dec'])] for r in a]),
                                       coords, atol=6.e-10,rtol=0)
            flux = np.array([float(r['delta_ujy']) for r in a])
            self.assertAlmostEqual(np.median(flux),float(row['blank_median_ujy']),places=9)
            self.assertAlmostEqual(1.4826022*np.median(abs(flux-np.median(flux))),
                                   float(row['blank_mad_ujy']),places=9)


    def test_independent_donor(self):
        additions = rows('common_psf_injections.csv', cp.OUT)
        self.assertEqual(len(additions), 90)
        for r in additions:
            self.assertEqual({r['anchor'], r['donor']}, set(cp.ANCHORS))
            self.assertAlmostEqual(float(r['constant_point_ujy'])+float(r['host_ujy']),100.)
            a = float(r['added_ujy'])
            step = float(r['recovered_ujy'])
            offset = float(r['constant_bias_ujy'])
            self.assertAlmostEqual(offset+a*float(r['point_response']),step,places=8)
            self.assertAlmostEqual(step-a,float(r['residual_ujy']),places=8)
            self.assertLess(abs(step-a),1.62)
            if r['width']=='1.6':
                self.assertLess(abs(float(r['point_response'])-1.),.023)
                self.assertLess(abs(offset),.567)
                self.assertLess(abs(step-a),1.424)


if __name__ == '__main__':
    unittest.main()
