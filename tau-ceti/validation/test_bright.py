"""Guard exclusions, calibration transfer and paired uncertainty calculations."""
from io import BytesIO
import json
import unittest
from zipfile import ZipFile
import numpy as np
import pandas as pd

from bright_archive import OUT, candidates, table_map
from fetch import digest
from bright import (ROOT, TAU, Prediction, calibrate, design, heldout, huber_batch,
                    paired, sign_p)
from data import Epochs, orbit, solve


class BrightTests(unittest.TestCase):
    def test_exclusion(self):
        d = candidates()
        self.assertEqual(d.split.value_counts().to_dict(),{'train':62,'test':31})
        self.assertNotIn(TAU, d.source_id.tolist())
        with self.assertRaises(ValueError):
            calibrate(d,'median',[])
        with self.assertRaises(ValueError):
            calibrate(d[d.split=='train'],'median',[d[d.split=='train'].iloc[0].source_id])

    def test_batch_csv(self):
        raw = b'source_id,transit_id,solution_id\n123,8,7\n234,7,7\n123,6,7\n'
        z = BytesIO()
        with ZipFile(z,'w') as f:
            f.writestr('gaia/epochs.csv',raw)
        self.assertEqual(table_map(raw,['123','234']),table_map(z.getvalue(),['123','234']))
        with self.assertRaises(ValueError):
            table_map(raw,['123','456'])
        with self.assertRaises(ValueError):
            table_map(raw+b'234,7,7\n',['123','234'])

    def test_robust_fit(self):
        rng = np.random.default_rng(84)
        x = design(3.31+rng.normal(size=75),1.045+rng.normal(size=75))
        truth = np.array([-200.,115.,40.])
        y = x@truth
        y[3] = 1.e5
        b = huber_batch(x[None],y[None])[0]
        np.testing.assert_allclose(b,truth,atol=1.e-4)
        self.assertAlmostEqual(sign_p(8,10),.109375)

    def test_joint_resampling(self):
        rng = np.random.default_rng(110)
        g = np.array([1,1,2,3,3,3])
        a = Prediction(rng.normal(size=6),rng.normal(size=6))
        b = Prediction(rng.normal(size=6),rng.normal(size=6))
        idx = rng.integers(3,size=(50,3))
        off = rng.normal(size=50)
        expected = []
        for i,gr in enumerate(idx):
            w = np.bincount(gr,minlength=3)[g-1]
            expected.append(np.sqrt(np.average(a.errors(off[i])**2,weights=w))-
                            np.sqrt(np.average(b.errors(0.)**2,weights=w)))
        np.testing.assert_allclose(paired(a,off,b,0.,g,idx),np.quantile(expected,[.025,.975]))
        np.testing.assert_allclose(np.sqrt(a.quadratic()@[1.,2.,4.]),a.score(2.))

    @unittest.skipUnless((ROOT/'work/astro.csv').exists(),'Local public Gaia cache required')
    def test_fast_folds(self):
        s = Epochs(ROOT/'work/astro.csv')
        for period in [None,128.,385.2]:
            x = s.h if not period else np.c_[s.h,orbit(s.time,s.h,period)]
            curve = heldout(s,period)
            for g in [3,25,26]:
                train = s.groups!=g
                for key,y in s.reduce(train)[-1].items():
                    z = y+.245
                    err = z[~train]-x[~train]@solve(x[train],z[train])
                    np.testing.assert_allclose(1000*err,curve[key].errors(-245.)[~train],atol=1e-8)

    @unittest.skipUnless((OUT/'summary.json').exists(), 'First run bright.py')
    def test_locked_inputs_and_peaks(self):
        meta = json.loads((OUT/'summary.json').read_text())
        for path, checksum in meta['digests'].items():
            self.assertEqual(digest((ROOT/path).read_bytes()), checksum, path)
        a = pd.read_csv(OUT/'roster.tsv',sep='\t',dtype={'source_id':str})
        ids = set(json.loads((ROOT/'bright_inputs.json').read_text())['tables'])
        self.assertEqual(ids,set(a.loc[a.raw.notna(),'source_id']))
        sample = a[a.status=='included']
        self.assertEqual(len(sample),meta['used'])
        self.assertTrue((sample.gate4>=.95).all() and (sample.groups>=15).all()
                        and (sample.visits>=30).all())
        self.assertEqual(len(sample[sample.split=='train']),meta['train'])
        self.assertTrue(set(a.source_id).isdisjoint({TAU}))
        v = pd.read_csv(OUT/'spectrum.tsv',sep='\t')
        t = pd.read_csv(OUT/'target.tsv',sep='\t')
        for row in pd.read_csv(OUT/'search.tsv',sep='\t').itertuples():
            curve = v[v.method==row.method]
            self.assertEqual(len(curve),842)
            self.assertAlmostEqual(curve.loc[curve.power.idxmax(),'period_d'],row.peak_d)
            self.assertAlmostEqual(curve.power.max(),row.peak_power)
            fit = t[(t.method==row.method) & (t.period_d==row.period_d)].iloc[0]
            self.assertAlmostEqual(fit.power,row.power,places=7)
            self.assertAlmostEqual(fit.offset,row.offset_uas,places=5)

    @unittest.skipUnless((OUT/'summary.json').exists(), 'First run bright.py')
    def test_public_tables(self):
        meta = json.loads((OUT/'summary.json').read_text())
        def read(key):
            return pd.read_csv(OUT/(key+'.tsv'),sep='\t',dtype={'source_id':str})
        roster = read('roster')
        test = read('test_stars')
        self.assertEqual(len(roster),93)
        self.assertEqual(len(test),5*meta['test'])
        self.assertEqual(set(test.source_id), set(roster[(roster.status=='included')&
                                                         (roster.split=='test')].source_id))
        for row in read('scores').itertuples():
            d = test[(test.method==row.method)&(test.calibration==row.calibration)]
            self.assertAlmostEqual(d.delta.median(),row.median_delta,places=5)
            self.assertEqual(sum(d.delta<0),row.better)
        e = read('target_errors')
        for row in read('target').itertuples():
            f = e[(e.method==row.method)&(e.period_d==row.period_d)]
            self.assertAlmostEqual(np.sqrt(np.mean(f.after**2)),row.corrected,places=5)
        t = pd.read_csv(OUT/'trials.tsv.gz',sep='\t')
        self.assertEqual(len(t),20*512)
        for row in read('recovery').itertuples():
            f = t[(t.method==row.method)&(t.period_d==row.period_d)&(t.amplitude_uas==row.amplitude_uas)]
            search = read('search')
            lvl = search[search.method==row.method].threshold99.iloc[0]
            above = f.peak>lvl
            good = (abs(f.best_d/row.period_d-1)<=.02)
            self.assertEqual(sum(above&good),row.recovered)
            self.assertEqual(sum(above&~good&(abs(f.best_d/365.25-1)<=.02)),row.annual_alias)
            self.assertEqual(sum(above),row.above)


if __name__ == '__main__':
    unittest.main()
