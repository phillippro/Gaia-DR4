"""Offline synthetic tests. Cached-data checks run when both archives are present."""
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from observations import (EPOCH, IDS, YEAR, gaia_visits, hst_table, hst_visits, project,
                          read_ccds, triad)
from orbit import Model, TARGET, density, fit
from run_joint import alignment, hst_only
from search import Scan, circular, reflex


def fixture():
    rng = np.random.default_rng(8)
    n = 64
    time = rng.uniform(-2.7, 2.5, n)
    angle = rng.uniform(-np.pi, np.pi, n)
    rows = pd.DataFrame(dict(year=np.tile(time, 2)+EPOCH, sig=.4, y=0.,
                             pf=np.tile(rng.uniform(-1, 1, n), 2),
                             u=np.tile(np.sin(angle), 2), v=np.tile(np.cos(angle), 2),
                             host=np.repeat(["A", "B"], n), block=np.tile(np.arange(n), 2)))
    hst = pd.DataFrame(dict(year=np.tile(np.linspace(2014.7, 2016.7, 12), 2),
                            sig=.3, y=0., pf=0., u=np.repeat([1., 0.], 12),
                            v=np.repeat([0., 1.], 12), host="H", block=np.tile(np.arange(64, 76), 2)))
    data = pd.concat([rows, hst], ignore_index=True)
    data["y"] = Model(data).predict(np.array([26., .34, .5, .83, 83., -210., -2769., 359., 501.,
                                               630., 960., -1090., -800., .1, -.2]))
    data["y"] += rng.normal(size=len(data)) * data.sig
    data.loc[10, "y"] += 125.
    return Model(data)


class JointTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = fixture()
        cls.null = fit(cls.model)
        cls.scan = Scan(cls.model, cls.null)

    def test_projection(self):
        origin = triad(100, 0)
        source = triad(100+1/3600, 0)
        east, north, delta = project([0., 90.], source, origin)
        np.testing.assert_allclose([east, north], [[0, 1], [1, 0]], atol=1e-9)
        np.testing.assert_allclose(delta, [0, 1000], atol=1e-6)

    def test_swap(self):
        data = self.model.rows.copy()
        p = self.null.p.copy()
        p[3] = 1/p[3]
        p[9:15] *= -1
        data.host = data.host.replace({"A": "B", "B": "A"})
        expected = self.model.predict(self.null.p)
        expected[self.model.hst] *= -1
        np.testing.assert_allclose(Model(data).predict(p), expected, atol=1e-9)

    def test_outlier_and_hst_label(self):
        self.assertLess(self.null.good[10], .001)
        self.assertAlmostEqual(self.null.p[3], .83, delta=.03)
        self.assertAlmostEqual(self.null.p[8], 501., delta=.4)
        _, good, _ = density(np.array([0., 10.]), np.ones(2)*.3, 0, "H", True)
        self.assertEqual(good[0], good[1])
        self.assertLess(good.max(), .001)

    def test_nested_and_sign(self):
        m = self.model
        for host in ("A", "B"):
            wave = m.wave(host, TARGET)
            np.testing.assert_allclose(m.predict(self.null.p) + wave @ np.zeros(4),
                                       m.y - self.null.residual, atol=1e-10)
            alt = fit(m, start=self.null, extra=wave)
            self.assertGreaterEqual(alt.ll, self.null.ll - 1e-6)
        np.testing.assert_allclose(m.wave("A", TARGET)[m.hst], -m.wave("B", TARGET)[m.hst])

    def test_drift_and_hst_only(self):
        m = self.model
        extended = Model(m.rows, frame_drift=True)
        np.testing.assert_allclose(extended.predict(np.r_[self.null.p, 0., 0.]), m.predict(self.null.p))
        delta = extended.predict(np.r_[self.null.p, 1., 0.]) - m.predict(self.null.p)
        np.testing.assert_allclose(delta, m.hst*m.u*m.t, atol=1e-9)
        h = m.rows[m.hst].copy()
        h["axis"] = np.where(h.u == 1, "east", "north")
        h["y"] = np.sin(2*np.pi*(h.year - EPOCH)*YEAR/TARGET)
        scores = hst_only(h)
        self.assertGreater(scores["degree_3"]["total"], 60.)

    def test_projection_matches_direct_fit(self):
        s = self.scan
        X = self.model.jacobian(self.null.p)
        y = s.root*self.null.residual

        def rss(A):
            weighted = s.root[:, None]*A
            p = np.linalg.lstsq(weighted, y, rcond=None)[0]
            return np.sum((y-weighted@p)**2)

        for i, h in enumerate(("A", "B")):
            Z = np.column_stack([X, self.model.wave(h, TARGET)])
            self.assertAlmostEqual(rss(X)-rss(Z), s.score[i, s.period == TARGET].item(), places=7)
        self.assertLessEqual(np.diff(1/s.period[s.blind][::-1]).max(), 1/(5*s.span)+1e-12)
        self.assertIn(214., s.period)
        self.assertIn(TARGET, s.period)
        self.assertGreater(s.period[-1], 520)

    def test_recovery_and_block_noise(self):
        s = self.scan
        noise = s.noise(np.random.default_rng(5), 20)
        sign = np.sign(noise/self.null.residual[:, None])
        np.testing.assert_array_equal(sign[:64], sign[64:128])
        np.testing.assert_array_equal(sign[128:140], sign[140:])
        for h in ("A", "B"):
            injected = self.model.wave(h, TARGET) @ circular(.51, .87, -.65)
            best = s.peaks(injected[:, None]).iloc[0]
            self.assertEqual(best.host, h)
            self.assertAlmostEqual(best.period_d, TARGET)
        self.assertAlmostEqual(reflex(TARGET, .179275, 35.4, 501.731), .574, places=3)
        self.assertEqual(reflex(TARGET, 0., 35.4, 501.731), 0.)

    @unittest.skipUnless(Path("observed/bedin2017.pdf").is_file() and
                         all(Path(f"observed/ccd_{sid}.csv").is_file() for sid in IDS.values()),
                         "Needs cached Gaia and HST")
    def test_archive(self):
        folder = Path("observed")
        table = hst_table(folder, True)
        self.assertEqual(len(table), 36)
        self.assertEqual(len(hst_visits(table)), 24)
        c = read_ccds(folder)
        g = gaia_visits(c)
        self.assertEqual(g.groupby("host").n.sum().to_dict(), {"A": 701, "B": 659})
        self.assertEqual(len(g)-g.block.nunique(), 70)
        self.assertEqual(len(gaia_visits(c, clean=True)), 106)
        base = fit(Model(g))
        check, _ = alignment(base, table)
        self.assertLess(check["rms_mas"], 3.)
        self.assertGreater(check["opposite_rms_mas"], 1000.)
        self.assertEqual(g.loc[np.argmax(abs(base.residual)), "transit"], "41607013688940420")


if __name__ == "__main__":
    unittest.main()
