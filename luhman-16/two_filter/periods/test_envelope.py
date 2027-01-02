"""Small regression cases for the familywise multi-model blind checks."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import numpy as np
from scipy.stats import binom
import envelope as env
from foundation import BENCH, LAWS, MODELS


class TestEnvelope(unittest.TestCase):
    def test_size(self):
        self.assertEqual(len(set(env.CELLS)),16)
        self.assertEqual(len(set(env.stage(i,h) for i in range(1008) for h in range(2))),2016)
        self.assertGreater(env.FIRST_STAGE,1_010_000)
        q = .025/2016/3
        for n,k in env.LOOKS:
            self.assertLess(binom.cdf(k,n,.05),q)
            self.assertGreater(binom.cdf(k+1,n,.05),q)
        self.assertLess(env.budgets()['total'],.05)

    def test_order(self):
        for x in (.05,.12,.76,BENCH):
            z = env.levels(x)
            self.assertTrue(all(p>q for p,q in zip(z,z[1:])))
            self.assertIn(BENCH,z)
            self.assertIn(x,z)

    def setUp(self):
        env.refs = {v:{law:2. for law in LAWS} for v in MODELS}
        env.datasets = dict.fromkeys(MODELS)

    @staticmethod
    def fake(d,stage,part,law,h,p,m,n,ecc):
        a = np.array([[n,n,n,n,n,0,19,0,0,0]])
        x = np.zeros((1,n,7))
        x[...,2] = 3.
        # Pass at look one, two or three. The last case fails all looks.
        count = (1 if m[0]>.18 else 3 if m[0]>.16 else 7 if m[0]>.15 else 14)
        x[:,:count,2] = 2.
        return dict(trials=x,audit=a)

    def test_stopping(self):
        with patch.object(env.sim,'survey_block',self.fake):
            for mass,n,k,ok in [(.20,300,1,1),(.17,700,6,1),(.155,1500,21,1),(.12,1500,42,0)]:
                r = env.test_cell(0,0,0,mass,env.CELLS[0])
                self.assertEqual((r['n'],r['k'+str(n)],r['passed']),(n,k,ok))
                self.assertEqual(r['noise_changed'],n)

    def test_resume(self):
        with TemporaryDirectory() as root, patch.object(env,'ROOT',Path(root)), \
             patch.object(env.sim,'survey_block',self.fake),patch.object(env,'primary',return_value=.12):
            self.assertGreater(env.task((0,0)),0)
            path = env.filename(0,0)
            rows = env.json.loads(path.read_text())
            win,fail,done = env.check(rows,0,0,.12,complete=True)
            self.assertTrue(done)
            self.assertAlmostEqual(win,.156)
            self.assertAlmostEqual(fail,.138)
            self.assertEqual(env.task((0,0)),0)
            path.write_text(env.json.dumps(rows[:16]))
            self.assertGreater(env.task((0,0)),0)
            self.assertEqual(env.json.loads(path.read_text()),rows)
            rows[0]['k300'] = 5
            with self.assertRaises(ValueError):
                env.check(rows,0,0,.12,complete=True)


if __name__=='__main__':
    unittest.main()
