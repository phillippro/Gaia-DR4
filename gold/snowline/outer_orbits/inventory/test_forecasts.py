"""Analytic tests of forecast risk and independent checks of the released tables."""
import unittest
import numpy as np
import pandas as pd

from five_model import INPUT, OUT
from forecast_check import integrate, loss
from validate_tail import N, FIRST


def table(name):
    return pd.read_table(OUT / (name + ".tsv"))


class Quadrature(unittest.TestCase):
    def test_uninformative(self):
        e = np.array([0.1, 0.4, 0.6, 0.8])
        groups = np.repeat([0, 1], 2)
        w = np.array([[1.0, 2.0, 3.0, 4.0]])
        stats, d = integrate(e, np.full(4, 37.0), w, groups)
        z = loss(stats[:, 0, :], d[:, :, 0, :], [0, 1], [0, 1])
        mu = np.average(e, weights=w[0])
        self.assertAlmostEqual(z["start"] ** 2, np.average((e - mu) ** 2, weights=w[0]))
        self.assertAlmostEqual(z["gain"], 0.0, places=10)
        # Poor predictions must be allowed to score below the baseline.
        bad = loss(stats[:, 0, :], d[:, :, 0, :], [0], [1])
        self.assertLess(bad["gain"], 0.0)

    def test_validation_outside_training_support(self):
        # At +300 m/s the closer of the two training velocities (+20)
        # dominates the conditional mean to machine precision even though
        # both unscaled Gaussian densities are vanishingly small.
        from visit_design import score_validation

        e = np.array([0.2, 0.8, 0.6, 0.8])
        dv = np.array([-20.0, 20.0, 300.0, 300.0])
        test = np.array([False, False, True, True])
        for resolution in (12, 24, 96):
            gain = score_validation(e, dv, 3.0, test, resolution=resolution)
            self.assertAlmostEqual(gain, 1.0 - np.sqrt(2.0), places=8)

    def test_resolved(self):
        e = np.tile([0.1, 0.75], 2)
        dv = np.tile([-100.0, 100.0], 2)
        stats, d = integrate(e, dv, np.ones((1, 4)), np.repeat([0, 1], 2))
        z = loss(stats[:, 0, :], d[:, :, 0, :], [1], [0])
        self.assertAlmostEqual(z["gain"], 1.0, places=6)

    def test_translation_and_groups(self):
        rng = np.random.default_rng(20261224)
        e = rng.uniform(0.1, 0.95, 200)
        split = np.repeat([0, 1, 2, 3], 50)
        dw = rng.normal(0.0, 10.0, len(e)) + 12.0 * e
        w = rng.uniform(0.5, 1.5, (2, len(e)))
        a, d = integrate(e, dw, w, split, resolution=8)
        b, h = integrate(e, dw + 30.0, w * 7.0, split, resolution=16)
        for i in range(2):
            r = loss(a[:, i, :], d[:, :, i, :], [0, 1, 3], [2])
            v = loss(b[:, i, :], h[:, :, i, :], [0, 1, 3], [2])
            for k in r:
                self.assertAlmostEqual(r[k], v[k], places=10)

    def test_cannot_duplicate_one_group(self):
        x = np.arange(10, dtype=float)
        with self.assertRaises(ValueError):
            integrate(x, x, np.ones((1, 10)), x * 0.0)
        with self.assertRaises(ValueError):
            integrate(x, x, -np.ones((1, 10)), x)


class Checks(unittest.TestCase):
    def test_two_independent_methods(self):
        from five_model import HERE, System
        from forecast_rv import information, get_draws, rv_orbit
        from visit_design import epoch, score_validation
        from prospects import velocity

        q = table("forecast_check")
        p = table("priorities").query("years==5 & noise==6").set_index("hd")
        for hd, mode, n in [(68988, "updated", 3), (72659, "gaps", 4)]:
            d = q[(q.hd == hd) & (q["mode"] == mode) & (q.variant == "reference")]
            b = d[d.comparison == "pooled"].iloc[0]
            np.testing.assert_allclose(
                [b.start, b.after, b.absolute],
                [p.loc[hd, k] for k in ("start", "after", "absolute")],
                atol=5.0e-6,
            )
            # A 24-step grid deposits velocities by linear interpolation.
            # Bound fractional error at 0.005 percentage points, then check
            # that the 96-step calculation agrees to 0.0005 percentage points.
            self.assertLess(abs(b.gain - p.loc[hd, "gain"]), 5.0e-5)
            a = d[d.comparison == "predict"]
            self.assertEqual(set(a.run), set(range(n)))
            np.testing.assert_allclose(
                [a.gain.min(), a.gain.max()],
                [p.loc[hd, "split_min"], p.loc[hd, "split_max"]],
                atol=5.0e-5,
            )
            path = HERE.parent / "inputs" if hd == 68988 else INPUT
            draws = get_draws(path / "draws", mode, hd)
            v = np.vstack(draws)
            t = np.array([epoch(hd, 2027), epoch(hd, 2032)])
            u = rv_orbit(v, t) if hd == 68988 else velocity(System(hd, None, gaps=True), v, t)
            dv = u[:, 1] - u[:, 0]
            z = information(v[:, 1], dv, 6.0, resolution=96)
            self.assertLess(abs(z["fractional_sd_gain"] - b.gain), 5.0e-6)
            split = np.repeat(np.arange(n), [len(draw) for draw in draws])
            for r in a.itertuples():
                check = score_validation(v[:, 1], dv, 6.0, split == r.run, resolution=96)
                self.assertLess(abs(check - r.gain), 5.0e-6)
        self.assertEqual(p.gain.idxmax(), 68988)
        self.assertEqual(p.absolute.idxmax(), 72659)

    def test_ranking_sensitivity(self):
        q = table("forecast_check")
        z = q[q.comparison == "pooled"]
        x = z[z["mode"] == "updated"]
        y = z[z["mode"] == "gaps"]
        self.assertGreater(x.gain.min(), y.gain.max())
        self.assertLess(np.ptp(x.absolute), 0.001)
        self.assertGreater(y.absolute.max(), x.absolute.max())
        self.assertLess(y.absolute.min(), x.absolute.min())

    def test_larger_ensembles(self):
        g = table("deeper_bridge")
        last = g.groupby("run").tail(1).set_index("run")
        self.assertEqual(set(last.index), set(range(FIRST, FIRST + 4)))
        self.assertTrue((last.particles == N).all())
        self.assertTrue((last.updates == 40).all())
        self.assertTrue((last.beta == 1.0).all())
        self.assertTrue((g.ess_step >= 0.729999 * N).all())
        self.assertTrue((g.max_step <= 0.00300001).all())
        self.assertTrue((last.lineages > 1).all())
        self.assertLess(last.largest_family.max(), 0.5)
        f = table("deeper_forecast")
        self.assertEqual(set(f.series), {"large", "cross"})
        self.assertEqual(len(f), 7 * (13 + 7))
        q = f[
            (f.series == "large") & (f.comparison == "run") & (f.variant == "reference")
        ].set_index("run")
        for k in last.index:
            with np.load(INPUT / "deeper" / f"gaps_{k}.npz") as r:
                p = r["p"]
            self.assertEqual(p.shape, (N, 20))
            self.assertAlmostEqual(p[:, 1].std(), q.loc[k, "start"], places=8)
            self.assertAlmostEqual(p[:, 1].std(), last.loc[k, "sd_e"], places=8)
            self.assertAlmostEqual(np.median(p[:, 1]), last.loc[k, "e_p50"], places=8)
            self.assertLess(abs(q.loc[k, "wide"] - last.loc[k, "in_both"]), 0.015)
        np.testing.assert_allclose(f.start - f.after, f.absolute, atol=1.0e-9)
        np.testing.assert_allclose(f.start, f.sd_e_check, atol=1.0e-9)
        self.assertTrue((f.ess_weight <= f.n + 1.0e-6).all())
        z = f[
            (f.series == "cross") & (f.variant == "reference") & (f.comparison == "run")
        ].set_index("run")
        self.assertEqual(z.n.tolist(), [32768, 65536])
        a = table("forecast_check")
        b = a[(a["mode"] == "gaps") & (a.variant == "reference") & (a.comparison == "pooled")].iloc[
            0
        ]
        c = f[(f.series == "large") & (f.variant == "reference") & (f.comparison == "pooled")].iloc[
            0
        ]
        for key in ("start", "after", "gain", "absolute"):
            self.assertAlmostEqual(z.loc[0, key], b[key], places=8)
            self.assertAlmostEqual(z.loc[1, key], c[key], places=8)


if __name__ == "__main__":
    unittest.main()
