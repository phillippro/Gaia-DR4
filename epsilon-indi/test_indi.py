"""Run from epsilon-indi with python3 -m unittest -v test_indi."""
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from indi_data import MAS, project, read_gaia, replay, supplemental, triad, visits
from indi_model import Model, kepler, relative
from run_indi import bootstrap

OBS = Path("observed")


def synthetic():
    rng = np.random.default_rng(239)
    t = np.repeat(np.linspace(2015., 2020., 47), 2)
    a = np.repeat(rng.uniform(-np.pi, np.pi, 47), 2)
    v = pd.DataFrame(dict(year=t, u=np.sin(a), v=np.cos(a), pf=np.sin(2*np.pi*t+a),
                          host=np.tile(["Ba", "Bb"], 47), sig=np.tile([1., 2.], 47),
                          y=0., pair=np.arange(94)//2))
    n = pd.DataFrame(dict(year=np.linspace(2004., 2013., 30), pa=120., rho=.6, srho=.001, spa=.1))
    return v, n


class GeometryChecks(unittest.TestCase):
    def test_projection_offset_and_sign(self):
        basis = triad(123, -56)
        second = triad(123+300/(MAS*np.cos(np.deg2rad(-56)))*180/np.pi, -56-500/3.6e6)
        u, v, offset = project([0., 90.], second, basis)
        np.testing.assert_allclose(offset, [-500., 300.], atol=.002)
        np.testing.assert_allclose(u, [0., 1.], atol=1e-5)
        np.testing.assert_allclose(v, [1., 0.], atol=1e-5)

    def test_kepler_apsides(self):
        x, y = kepler([2000., 2005., 2010.], 10., .5, 2000.)
        np.testing.assert_allclose(x, [.5, -1.5, .5])
        np.testing.assert_allclose(y, 0, atol=1e-12)

    def test_common_error_and_singleton(self):
        v, n = synthetic()
        m = Model(v.iloc[:3], n.iloc[:0], common=.7)
        r = np.array([.9, -3., 1.2])
        C = np.diag([1., 4., 1.]) + .7**2 * np.array([[1,1,0], [1,1,0], [0,0,1]])
        self.assertAlmostEqual(m.whiten(r) @ m.whiten(r), r @ np.linalg.solve(C, r))
        W = m.whiten(np.eye(3))
        np.testing.assert_allclose(W @ C @ W.T, np.eye(3), atol=1e-13)

    def test_exact_synthetic_joint_recovery(self):
        v, n = synthetic()
        truth = np.array([10.7, .475, 2010.27, .68, 210., -280., 3980., -2520., 274.,
                          -366., -90., 433., 321.])
        e, north = relative(truth, n.year.to_numpy())
        n["pa"] = np.rad2deg(np.arctan2(e, north))
        n["rho"] = np.hypot(e, north)/1000
        gaia = Model(v, n)
        v["y"] = gaia.predict(truth)[:len(v)]
        fit = Model(v, n).fit()
        np.testing.assert_allclose(fit.p, truth, atol=1.e-6)
        self.assertLess(np.max(abs(fit.residual)), 1e-6)

    def test_published_tables(self):
        s = json.loads(Path("results/summary.json").read_text())
        c = pd.read_csv("results/sensitivity.csv").set_index("case")
        log = pd.read_csv("results/pair_audit.csv", dtype={"transit_a": str, "transit_b": str})
        self.assertEqual(len(log), 82)
        self.assertEqual(int(log.selected.sum()), 45)
        self.assertFalse(log.loc[log.selected, "same_id"].any())
        self.assertTrue((log.loc[log.blend, "transit_a"] == log.loc[log.blend, "transit_b"]).all())
        self.assertAlmostEqual(c.at["joint", "q"], s["joint"]["q"], places=6)
        self.assertEqual(s["joint"]["dof"], 153)
        lo, hi = s["q_delta_chi2_1"]
        self.assertTrue(lo < s["joint"]["q"] < hi)
        self.assertLess(abs(c.at["gaia_only", "q"] - c.at["joint", "q"]), .002)
        self.assertLess(abs(c.at["common_1", "q"] - c.at["common_0", "q"]), .002)


@unittest.skipUnless((OBS / "chen2022.pdf").is_file() and (OBS / "paired.csv").is_file(),
                     "Download Gaia and run run_indi.py for the observational checks")
class RealDataChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ccd = read_gaia(OBS)
        cls.g = visits(cls.ccd)
        cls.n, _, _ = supplemental(OBS, offline=True)
        cls.m = Model(cls.g, cls.n)
        cls.fit = cls.m.fit()

    def test_reproduce_legacy_and_cuts(self):
        h, grid = replay(OBS, self.ccd)
        self.assertEqual((len(h), h.blend.sum(), h.multi.sum()), (82, 8, 29))
        self.assertFalse(h.loc[h.blend, "agis"].any())
        self.assertEqual(self.g.host.value_counts().to_dict(), {"Ba": 57, "Bb": 45})
        self.assertEqual(self.g.paired.sum(), 90)
        self.assertFalse(self.g.multipeak.any())
        self.assertEqual(len(visits(self.ccd, single=False)), 160)
        for key, accel, q in [("all", True, .1), ("agis", True, .542),
                              ("single", True, .658), ("single", False, .788)]:
            d = grid[(grid["sample"] == key) & (grid.acceleration == accel)]
            self.assertAlmostEqual(d.at[d.score.idxmin(), "q"], q)

    def test_joint_and_gaia_only_multistart(self):
        for table, target in [(self.n, .790777), (self.n[:0], .790157)]:
            m = Model(self.g, table)
            for start in ([10, .43, 2009.85, .35], [12, .6, 2010.65, 1.25], [14, .7, 2008.9, .95]):
                f = m.fit(np.array(start))
                self.assertAlmostEqual(f.p[3], target, places=5)

    def test_joint_outputs(self):
        info = json.loads(Path("results/summary.json").read_text())
        for k, x in self.fit.summary().items():
            np.testing.assert_allclose(x, info["joint"][k], rtol=1e-5)
        for q in info["q_delta_chi2_1"]:
            r = self.m.fit(self.fit.p, fixed_q=q).white
            self.assertAlmostEqual(r @ r - self.fit.white @ self.fit.white, 1, places=5)
        self.assertLess(info["gaia_extrapolation_rms_mas"]["Bb_minus_Ba"], 5.)
        self.assertGreater(info["gaia_extrapolation_rms_mas"]["reversed"], 1000.)

    def test_bootstrap_blocks(self):
        result = bootstrap(self.m, self.fit, 4, 42)
        self.assertEqual(result["gaia_blocks"], 31)
        self.assertEqual(result["naco_blocks"], 29)
        self.assertTrue(.7 < result["quantiles"]["q"]["p50"] < .9)


if __name__ == "__main__":
    unittest.main()
