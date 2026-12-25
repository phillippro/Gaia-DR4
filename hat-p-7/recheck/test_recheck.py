"""Small checks, including an independent test of the saved phase contrasts."""
import hashlib
from itertools import product
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from compare import check_ic, measure, paired, sign_flip, summarise

HERE = Path(__file__).resolve().parent
DATA = HERE / 'results'


class MethodTests(unittest.TestCase):
    def test_cluster_sign_flip(self):
        for values in ([0,0], [4,4,-3], [4]*6, [1,-2,3,-4,0]):
            totals = [abs(np.dot(values, signs)) for signs in product([-1,1], repeat=len(values))]
            self.assertEqual(sign_flip(values), np.mean(np.array(totals) >= abs(sum(values))))
        self.assertEqual(sign_flip([4]*6), .03125)

    def test_matched_exposure(self):
        a = np.zeros((2,7))
        a[:,2] = [.4, .41]
        a[:,5] = [10., 9.]
        self.assertTrue(np.isnan(measure(None, 0, 11)['excite40']))
        self.assertTrue(np.isnan(measure(a, 200, 10)['cross10']))
        for field in ['excite40', 'cross10']:
            self.assertEqual(measure(a, 100, 11)[field], 0)
            self.assertEqual(measure(a, 200, 11)[field], 1)

    def test_invalid_pair(self):
        sample = pd.DataFrame(product(range(2), range(4), range(2)), columns=['id','phase','B'])
        sample['event'] = sample.B.astype(float)
        with self.assertRaisesRegex(ValueError, 'Unmatched'):
            paired(sample.iloc[1:], 'event')
        sample.loc[:1,'event'] = np.nan
        result = paired(sample, 'event')
        self.assertEqual((result['pairs'], result['systems'], result['delta']), (4,1,100))

    def test_imaging(self):
        d = pd.read_csv(DATA / 'imaging.tsv', sep='\t')
        for method, count, location in [('pilot',5,(84,238)), ('shrink_0.65',2,(72,230))]:
            group = d[d.method == method].set_index('object')
            t = group.loc['KOI-0002']
            self.assertEqual((t.peak_mas,t.peak_deg), location)
            self.assertEqual(len(group), 7)
            self.assertEqual((group.drop('KOI-0002').peak_pct >= t.peak_pct).sum(), count)


class ArchiveTests(unittest.TestCase):
    def test_boundary_followup(self):
        d = pd.read_csv(DATA / 'branches.tsv', sep='\t')
        changed = d.pivot(index='j', columns='step', values='trigger')
        ids = set(changed.index[changed.main != changed.half])
        cases = pd.read_csv(DATA / 'boundary.tsv', sep='\t')
        self.assertEqual(set(cases[cases.changed_route == 1].j), ids)
        self.assertEqual(set(cases.j), ids.union({j ^ 1 for j in ids}))
        self.assertTrue((cases.groupby(['j','step']).size().unstack() == 1).all().all())
        self.assertEqual(set(cases.step), {'main','half','quarter'})
        self.assertTrue(cases.drift.between(0, 1e-4).all())
        self.assertTrue((cases.trigger.eq('end') == (cases.last_yr == 1e6)).all())

    def test_saved_experiment(self):
        meta = json.loads((DATA / 'run.json').read_text())
        raw = (DATA / 'initial.tsv').read_bytes().replace(b'\t', b',')
        self.assertEqual(hashlib.sha256(raw).hexdigest(), meta['ic_sha256'])
        self.assertEqual(meta['sha256'],json.loads((DATA / 'imaging.json').read_text())['sha256'][meta['file']])
        ic = pd.read_csv(DATA / 'initial.tsv', sep='\t')
        check_ic(ic)
        df = pd.read_csv(DATA / 'branches.tsv', sep='\t')
        self.assertEqual(len(df), 384)
        for step in ('main', 'half'):
            a = df[df.step == step].sort_values('j')
            np.testing.assert_array_equal(a.j, np.arange(192))
            np.testing.assert_array_equal(a.j, 8*(a.id-50)+2*a.phase+a.B)
            np.testing.assert_array_equal(a.source, np.repeat(ic.source.to_numpy(),2))
            np.testing.assert_allclose(a.q0, np.repeat(ic.qc.to_numpy(),2))
            self.assertTrue((a.trigger.eq('direct') == (a.q0 < 8)).all())
            self.assertTrue(a.drift.between(0,1e-4).all())
        for window, keys in [('paired',['step','id','phase']), ('shared',['id','phase'])]:
            yr = df.groupby(keys).t0.transform('min')
            np.testing.assert_array_equal(yr, df[window+'_yr'])
            for event, allowed, flag in [('cross10', df.q0>10, df[window+'_qmin']<10),
                                         ('excite40', df.q0>=8, df[window+'_emax']>.4)]:
                actual = df[window+'_'+event]
                valid = allowed & (yr>0)
                self.assertTrue(actual[~valid].isna().all())
                np.testing.assert_array_equal(actual[valid], flag[valid])
        expected = pd.read_csv(DATA / 'tests.tsv', sep='\t')
        pd.testing.assert_frame_equal(summarise(df), expected, check_dtype=False, atol=1e-10)
        for r in expected.itertuples():
            column = r.window + '_' + r.endpoint
            rows = df[df.step == r.step].sort_values('j').dropna(subset=[column])
            counts = rows[column].values.reshape(-1,4,2).sum(axis=1)
            np.testing.assert_array_equal(counts.sum(axis=0), [r.without, r.withB])
            delta = counts[:,1]-counts[:,0]
            nonzero = delta[delta != 0]
            tail = [abs(np.dot(nonzero, signs)) >= abs(delta.sum())
                    for signs in product([-1,1], repeat=len(nonzero))]
            self.assertAlmostEqual(np.mean(tail), r.p)


if __name__ == '__main__':
    unittest.main()
