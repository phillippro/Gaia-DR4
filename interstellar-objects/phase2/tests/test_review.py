import unittest, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from robust import *


class Tests(unittest.TestCase):
    def test_stationary_moving(self):
        t = np.arange(8) * 4.86
        var = np.full(8, 9.0)
        for speed in (-4.0, 0.0, 4.0):
            fit = summarize(mixture(t, t * speed + 3, var))
            self.assertLess(abs(fit["slope"] - speed), 0.002)
            self.assertTrue(fit["lo"] < speed < fit["hi"])
            self.assertTrue(fit["logBF"] > 10 if speed else fit["logBF"] < -1)

    def test_spike(self):
        t = np.arange(8) * 4.86
        y = t * 4
        y[-1] -= 100
        q = mixture(t, y, np.full(8, 9.0))
        fit = summarize(q)
        self.assertGreater(fit["outprob"][-1], 0.99)
        self.assertLess(abs(fit["slope"] - 4), 0.1)
        z = summarize(mixture(t, y + 67891, np.full(8, 9.0)))
        self.assertAlmostEqual(z["logBF"], fit["logBF"], places=8)

    def test_link(self):
        t = np.arange(8) * 4.86
        v = np.full(8, 9.0)
        m = mixture(t, t * 4, v)
        s = mixture(t, t * 0, v)
        for q, label in [([m, m], "linked"), ([m, s], "mixed"), ([s, s], "static")]:
            o = joint(q, [4.0, 4.0], [[1.0, 0, 0]] * 2, [-10000, 10000], 20000)
            self.assertEqual(o["model"], label)
            self.assertAlmostEqual(sum(o[k] for k in o if k.startswith("p_")), 1)

    def test_inventory(self):
        a = pd.read_csv(R / "Gaia_ISO_8_sources.csv")
        self.assertEqual(set(a.tid), set(sel.tid))
        self.assertEqual(a.tid.dtype, np.int64)
        self.assertEqual(
            (len(a), a.raw.sum(), a.n.sum(), (a.n >= 3).sum()), (17, 99, 71, 15)
        )
        q = pd.read_csv(R / "loo.csv")
        self.assertEqual(len(q), 69)
        self.assertEqual(
            set(q.excluded),
            set(pd.read_csv(R / "points.csv").query("tid!=65842655785973368").obs),
        )
        self.assertLess((a.projected - a.original).abs().max(), 0.001)
        self.assertEqual(len(a[a.loo_min_logBF > 3]), 2)
        f = pd.read_csv(R / "field.csv")
        self.assertEqual(sum(f.other_repeats > 0), 11)
        self.assertEqual(f[f.source_id == -4165652495].other_repeats.tolist(), [6, 7])
        self.assertGreater(a[a.source_id == -4165652495].min_logBF.min(), 6.0)

    def test_archives(self):
        g = pd.read_csv(R / "ground_fits.csv", dtype={"tid": str, "tag": str})
        self.assertEqual(sum(g["mode"] == "chain"), 32)
        self.assertEqual(len(g), 92)
        self.assertFalse((g[g["mode"] == "chain"].reduced < 3).any())
        x = pd.read_csv(R / "heldout.csv")
        self.assertEqual(len(x), 4)
        self.assertGreater(x.miss_arcsec.min(), 120)
        j = pd.read_csv(R / "jplcheck.csv")
        self.assertLess(j[j.name == "2016YV31_G96"].sep.max(), 0.7)
        self.assertGreater(j[j.name == "2016YV31_gaia"].sep.min(), 16000)
        self.assertTrue(set(g.tid.dropna()).issubset(set(sel.tid.astype(str))))


if __name__ == "__main__":
    unittest.main()
