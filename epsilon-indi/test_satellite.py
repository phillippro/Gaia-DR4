"""Deterministic checks for the companion search and released simulation summaries."""
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from inject_satellite import winners, inject_wave, MASSES, PERIODS
from run_satellite import inputs
from satellite import (HOSTS, DATE_BIN, Scan, circle, reflex, stability, tail,
                       template, time_blocks)
from satellite_dynamics import lift, initial

OUT = Path("satellite_results")


class Results(unittest.TestCase):
    def test_fap_and_maxima(self):
        for prefix in ("", "gaia_"):
            info = json.loads((OUT/(prefix+"search.json")).read_text())
            obs = pd.read_csv(OUT/(prefix+"periodogram.csv"))
            self.assertEqual(len(obs), info["grid"])
            self.assertTrue(np.all(np.diff(obs.period_d) < 0))
            for kind in ("wild", "gaussian"):
                null = pd.read_csv(OUT/(prefix+kind+"_maxima.csv"))
                self.assertEqual(len(null), info[kind]["draws"])
                np.testing.assert_allclose(null.gain, null[["Ba","Bb"]].max(axis=1))
                for h in HOSTS:
                    self.assertAlmostEqual(info[kind][h]["host_fap"], tail(null[h], obs[h].max()))
                    self.assertAlmostEqual(info[kind][h]["both_hosts_fap"], tail(null.gain, obs[h].max()))
                threshold = np.quantile(null.gain, .99, method="higher")
                self.assertAlmostEqual(info[kind]["threshold_99"], threshold, places=5)
                self.assertLess(obs[["Ba","Bb"]].to_numpy().max(), threshold)

    def test_injection_accounting(self):
        t = pd.read_csv(OUT/"recovery.csv")
        self.assertEqual(len(t), 4*len(MASSES)*len(PERIODS))
        np.testing.assert_array_equal(t.recovered + t.alias + t.wrong_host, t.detections)
        self.assertTrue((t.detections <= t.trials).all())
        np.testing.assert_allclose(t.recovery, t.recovered/t.trials)
        self.assertTrue((t.low95 <= t.recovery + 1.e-12).all())
        self.assertTrue((t.high95 >= t.recovery - 1.e-12).all())
        for s in pd.read_csv(OUT/"limits.csv").itertuples():
            sub = t[(t.host == s.host) & (t.noise == s.noise) & (t.period_d == s.period_d)]
            for frac, mass in [(.5, s.m50_mj), (.9, s.m90_mj)]:
                ok = [x for x in sub.mass_mj if sub.loc[sub.mass_mj >= x,"recovery"].min() >= frac]
                self.assertTrue((not ok and np.isnan(mass)) or (ok and ok[0] == mass))

    def test_stability_and_energy(self):
        info = json.loads((OUT/"search.json").read_text())
        for h, ref in zip(HOSTS, [205.258, 188.956]):
            self.assertAlmostEqual(stability(info["null"], h)["period_d"], ref, places=3)
        d = pd.read_csv(OUT/"dynamics.csv")
        self.assertEqual(set(d.mirror), {-1, 1})
        self.assertEqual(len(d[d.integrator == "ias15"]), 2)
        self.assertTrue((d.loc[d.integrator == "ias15", "max_relative_energy_drift"] < 1.e-8).all())
        self.assertTrue((d.loc[d["sample"] == "joint", "max_relative_energy_drift"] < 1.e-6).all())

    def test_projected_circle(self):
        z = circle(.3, 1.7, -.25).reshape(2, 2)
        np.testing.assert_allclose(np.linalg.svd(z, compute_uv=False), [1., .25])
        up, down = lift(z, 1), lift(z, -1)
        np.testing.assert_allclose(up[:2], down[:2])
        np.testing.assert_allclose(up[2], -down[2])
        self.assertAlmostEqual(reflex(365.25, 1, 1047.35, 100), 100/1047.35)


@unittest.skipUnless(Path("observed/chen2022.pdf").exists(), "Run download.py and run_indi.py first")
class Search(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m, cls.f = inputs(Path("observed"))
        cls.scan = Scan(cls.m, cls.f, np.array([1.2, 4., 26.17, 68.38, 109.9, 203.]))

    def test_host_sign_and_time_rounding(self):
        m = self.m
        a, b = [template(m, h, 1.2)[0] for h in HOSTS]
        np.testing.assert_allclose(a[m.ng:], -b[m.ng:])
        np.testing.assert_allclose(a[:m.ng][m.g.host == "Bb"], 0)
        np.testing.assert_allclose(b[:m.ng][m.g.host == "Ba"], 0)
        np.testing.assert_allclose(np.linalg.norm(a[m.ng:], axis=1), np.sinc(DATE_BIN/1.2))
        blocks = time_blocks(m)
        np.testing.assert_array_equal(blocks[m.first], blocks[m.second])
        np.testing.assert_array_equal(blocks[m.ng:m.ng+len(m.n)], blocks[m.ng+len(m.n):])

    def test_direct_least_squares_and_injected_host(self):
        m, scan = self.m, self.scan
        for h, host in enumerate(HOSTS):
            X = template(m, host, 68.38)[0]
            W = m.whiten(X)
            y = self.f.white
            full = np.column_stack([scan.binary, W])
            r = y - full@np.linalg.lstsq(full, y, rcond=None)[0]
            self.assertAlmostEqual(y@y-r@r, scan.scores[h, 3], places=4)
            injected = X@circle(1.1, .7, -.5)*2.
            win = scan.maxima(m.whiten(injected[:, None])).iloc[0]
            self.assertEqual(win.host, host)
            self.assertEqual(win.period_d, 68.38)
            f = m.fit(self.f.p, data=m.predict(self.f.p)+injected, extra=X)
            np.testing.assert_allclose(f.p[-4:], 2*circle(1.1, .7, -.5), atol=1e-6)

    def test_fast_injection_matches_grid(self):
        m, scan = self.m, self.scan
        rng = np.random.default_rng(123)
        data = scan.noise(rng, 8, "wild")
        geom = circle(rng.normal(size=8), rng.normal(size=8), rng.uniform(-1,1,8))
        unit = inject_wave(m, "Bb", 26.17, geom, np.zeros_like(data))
        bank = scan.bank.reshape(-1,len(m.year))
        def proj(x):
            return (bank @ x.astype(np.float32)).reshape(-1,4,8)
        amps = np.array([0., .5, 2.], dtype=np.float32)
        best, idx = winners(proj(data), proj(unit), amps)
        for k, x in enumerate(amps):
            p = scan.power(data + x*unit).reshape(-1,8)
            np.testing.assert_allclose(best[k], p.max(axis=0), rtol=1.e-5)
            np.testing.assert_array_equal(idx[k], p.argmax(axis=0))

    def test_nonlinear_refit_and_nbody_initialization(self):
        d = pd.read_csv(OUT/"peaks.csv")
        self.assertLess(abs(d.nonlinear_grid_gain - d.gain).max(), .02)
        for r in d.loc[d["rank"] == 1].itertuples():
            wave = template(self.m, r.host, r.refined_day)[0]
            fit = self.m.fit(self.f.p, extra=wave)
            self.assertAlmostEqual(self.f.white@self.f.white-fit.white@fit.white, r.refined_gain, places=5)
            sim, a, _ = initial(self.f.p, r, 1)
            inner, outer = sim.orbits()
            self.assertAlmostEqual(inner.a, a, places=10)
            self.assertAlmostEqual(inner.P*365.25, r.refined_day, places=8)
            self.assertAlmostEqual(outer.P, self.f.p[0], places=7)


if __name__ == "__main__":
    unittest.main()
