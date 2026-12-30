"""Independent reconstruction of the calibration and observing-condition checks."""
from collections import defaultdict
from pathlib import Path
import math
import sys
import unittest

import numpy as np

P = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(P / 'src'))
from phot import Event, RES, U, rows
from raw_ztf import CAL

CHECKS = P / 'checks'


class ReviewFits(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = {r['id']:r for r in rows('reduction_forced.csv') if r['band']=='r' and r['use']=='1'}
        cls.frames = rows('peak_frames.csv', CHECKS)
        cls.variants = rows('peak_variants.csv', CHECKS)
        cls.diag = {(r['window'],r['mode']):r for r in rows('airmass.csv', CHECKS)}
        cls.epoch = defaultdict(list)
        for r in rows('airmass_weights.csv', CHECKS):
            cls.epoch[r['window'],r['mode']].append(r)

    def test_original_image_fits(self):
        data = [r for r in self.frames if r['mode']=='original']
        self.assertEqual(len(data), 63)
        self.assertEqual(sum(float(r['wt'])>0 for r in data), 4)
        self.assertEqual(len(self.frames), 504)
        for r in data:
            entry = self.raw[r['id']]
            for prefix in ['target','check']:
                self.assertAlmostEqual(float(r[prefix+'_ujy']), U*float(entry[prefix+'_flux']),places=6)
                self.assertAlmostEqual(float(r[prefix+'_chi']), float(entry[prefix+'_chi']),places=6)
        self.assertTrue((CHECKS/'peak_stamps.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n'))

    def test_calibration_perturbations(self):
        self.assertEqual(len(self.variants),12)
        for row in self.variants:
            data = [r for r in self.frames if r['mode']==row['mode']
                    and int(r['n_cal'])>=int(row['min_required'])]
            if row['mode'].startswith('omit_'):
                excluded = row['mode'][5:]
                self.assertIn(excluded, CAL)
                self.assertTrue(all(excluded not in r['calibrators'].split('|') for r in data))
            self.assertEqual(len(data),4+int(row['n_ref']))
            target = comp = 0.
            for field in ('672','673'):
                sub = [r for r in data if r['field']==field]
                p = [r for r in sub if float(r['wt'])>0]
                q = [r for r in sub if float(r['wt'])<0]
                scale = -sum(float(r['wt']) for r in p)/sum(float(r['wt']) for r in q)
                for r in sub:
                    w = float(r['wt'])
                    if w<0:
                        w *= scale
                    target += w*float(r['target_ujy'])
                    comp += w*(float(r['check_ujy'])-float(r['expected_ujy']))
            self.assertAlmostEqual(target,float(row['delta_ujy']),places=6)
            self.assertAlmostEqual(comp,float(row['check_delta_ujy']),places=6)
            self.assertAlmostEqual(target-comp,float(row['subtract_check_ujy']),places=6)
        k = {r['mode']:r for r in self.variants}
        self.assertAlmostEqual(float(k['centroid']['delta_ujy']),35.31259,places=4)
        self.assertLess(float(k['centroid']['max_shift_px']),.35)

    def test_feasibility(self):
        self.assertEqual(len(self.diag),18)
        self.assertEqual({k for k,d in self.diag.items() if d['status']=='infeasible'},
                         {('chosen','airmass'),('chosen','airmass_seeing')})
        self.assertEqual(set(self.epoch),{k for k,d in self.diag.items() if d['status']=='ok'})
        # The peak mean in this field is higher than every eligible reference
        # airmass. A nonnegative weighted mean cannot reach it.
        group = [r for r in self.epoch['chosen','inverse_error'] if r['field']=='672']
        obs = [float(r['airmass']) for r in group if float(r['wt'])<0]
        p = [r for r in group if float(r['wt'])>0]
        peak = sum(float(r['airmass'])*float(r['wt']) for r in p)/sum(float(r['wt']) for r in p)
        self.assertLess(max(obs),peak)

    def test_balance(self):
        for k, frames in self.epoch.items():
            self.assertEqual(set(r['field'] for r in frames),{'672','673'})
            self.assertEqual(len(set(r['id'] for r in frames)),len(frames))
            for rec in frames:
                v = self.raw[rec['id']]
                self.assertEqual(rec['field'],v['field'])
                self.assertAlmostEqual(float(rec['flux_ujy']),U*float(v['target_flux']),places=6)
                self.assertAlmostEqual(float(rec['airmass']),float(v['airmass']))
                self.assertAlmostEqual(float(rec['seeing']),float(v['seeing']))
                self.assertEqual(float(rec['wt'])>0,40<=float(v['t'])<52)
            for name in ('672','673'):
                part = [r for r in frames if r['field']==name]
                self.assertAlmostEqual(sum(float(r['wt']) for r in part),0.,places=7)
                if k[1].startswith('airmass'):
                    self.assertAlmostEqual(sum(float(r['wt'])*float(r['airmass']) for r in part),0.,places=7)
                if k[1]=='airmass_seeing':
                    self.assertAlmostEqual(sum(float(r['wt'])*float(r['seeing']) for r in part),0.,places=7)

    def test_reported_changes(self):
        ev = Event()
        index = {k:i for i,k in enumerate(ev.ids)}
        for k, group in self.epoch.items():
            record = self.diag[k]
            w = np.zeros(len(ev.ids))
            for row in group:
                w[index[row['id']]] = float(row['wt'])
            self.assertAlmostEqual(sum(w[w>0]),1.,places=8)
            self.assertAlmostEqual(-sum(w[w<0]),1.,places=8)
            self.assertAlmostEqual(1./sum(w[w<0]**2),float(record['effective_n']), places=6)
            self.assertAlmostEqual(w@ev.flux*U,float(record['delta_ujy']),places=6)
            # Once balanced, the whole field-offset component should cancel.
            var = w@(ev.gp+ev.noise)@w
            self.assertAlmostEqual(U*math.sqrt(var),float(record['error_ujy']),places=6)
            self.assertAlmostEqual(sum(float(r['check_residual_ujy'])*float(r['wt']) for r in group),
                                   float(record['check_delta_ujy']),places=6)
        for name, n, f, err in [('all_before',157,37.926,4.742),('pre_trigger',138,38.039,5.975),
                               ('before_and_late',167,34.832,3.999)]:
            r = self.diag[name,'airmass_seeing']
            self.assertEqual(int(r['n_available']),n)
            self.assertAlmostEqual(float(r['delta_ujy']),f,places=3)
            self.assertAlmostEqual(float(r['error_ujy']),err,places=3)


if __name__=='__main__':
    unittest.main()
