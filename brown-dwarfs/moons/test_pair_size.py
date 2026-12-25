"""Geometry, uncertainty and robust deletion checks on synthetic observations."""
import unittest
from types import SimpleNamespace

import numpy as np

from pair_size import Profile, grouped_f, measure, physical_scale
from predict_size import MODELS, bank, predictions, select
from relative import prepare
from search import reflex, wave
from survey import SEED
from test_pair_search import entry, pair


class SizeTests(unittest.TestCase):
    def test_boundary_for_all_host_masses(self):
        for day, plx in [(1.2, 7.0), (831.8, 200.0)]:
            x = np.geomspace(0.001, 1e5, 10001)
            r = reflex(day, np.minimum(0.3 * x, 13), x, plx)
            axis = reflex(day, 13, 21.8, plx)
            scale = physical_scale(day, plx, axis)
            self.assertGreater(scale["envelope_mas"], r.max())
            self.assertAlmostEqual(scale["envelope_mas"] / r.max(), 1, places=3)
            self.assertAlmostEqual(scale["host_max_at_13_mj"], 21.8)
            self.assertAlmostEqual(scale["ratio_min_at_13"], 13 / 21.8)
            self.assertAlmostEqual(reflex(day, 13, 13 / 0.30, scale["required_parallax_mas"]), axis)
            self.assertTrue(np.isnan(physical_scale(day, plx, axis * 10)["ratio_min_at_13"]))

    def test_isotropic_profile(self):
        # For R=I and C=diag(5,3), fit by clipping each singular value.
        v = np.array([5.0, 0.0, 0.0, 3.0])
        fit = Profile(np.eye(4), v)
        for limit in [0.0, 0.2, 2.0, 3.0, 3.5, 4.9, 5.0, 6.0]:
            delta, c = fit.fit(limit)
            np.testing.assert_allclose(c, np.minimum(v, limit), atol=1.0e-10)
            self.assertAlmostEqual(delta, sum((v - c) ** 2), places=9)
            self.assertAlmostEqual(fit.lower(delta)[0], min(limit, 5.0), places=8)

    def test_grouped_draws_against_full_fit(self):
        rng = np.random.default_rng(7)
        n = 64
        x = rng.normal(size=(n, 9))
        y = rng.normal(size=n)
        q = np.linalg.qr(x)[0]
        residual = y - q @ (q.T @ y)
        labels = np.arange(n) // 4
        measured = grouped_f(q[:, :-4], q[:, -4:], residual, labels, "123", 89)
        signs = np.random.default_rng([SEED, 930, 123]).integers(2, size=(89, 16), dtype=np.int8)
        draws = (
            residual[:, None]
            * (2.0 * signs[:, labels].T - 1.0)
            / np.sqrt(1.0 - np.diag(q @ q.T))[:, None]
        )

        def rss(mat):
            return np.sum((draws - mat @ np.linalg.lstsq(mat, draws, rcond=None)[0]) ** 2, axis=0)

        free = rss(x)
        expected = (rss(x[:, :-4]) - free) * (n - 9) / (4 * free)
        np.testing.assert_allclose(measured, expected, rtol=1.0e-10, atol=1.0e-11)

    def test_fit_every_period_again(self):
        frames, options = pair()
        _, (s, _, _) = prepare((entry(frames, options), 1))
        tags, w = bank(s.data)
        j = len(tags) // 4
        # A highly significant injected orbit, exactly at one template.
        c = np.array([3.0, 1.0, 2.0, -0.1])
        y = w[j] @ c + s.x @ np.arange(s.x.shape[1])
        caps = {k: np.full(len(w), a) for k, a in zip(MODELS[1:4], [0.3, 0.8, 1.4])}
        cases = select(s.x, y, w, caps)
        self.assertEqual(cases["free"][0], j)
        np.testing.assert_allclose(cases["free"][1], c, atol=1.0e-10)
        self.assertTrue(np.all(np.diff([cases[k][2] for k in MODELS]) > 0))
        for k in caps:
            self.assertAlmostEqual(
                np.linalg.norm(cases[k][1].reshape(2, 2), ord=2), caps[k][0], places=7
            )

    def test_omitted_visits_cannot_choose_the_orbit(self):
        frames, options = pair()

        def first_holdout():
            rows = []
            for row in predictions((entry(frames, options), 1)):
                if row["method"] == "groups" and row["fold"] == 0:
                    rows.append(row)
                    if len(rows) == 10:
                        break
            return rows

        original = first_holdout()
        frames["400"].loc[0, "y"] += 100.0
        frames["300"].loc[0, "y"] -= 400.0
        changed = first_holdout()
        self.assertEqual(len(original), 10)
        for a, b in zip(original, changed):
            for key in ("grid_day", "axis_mas", "phase", "ecc", "train_chi2"):
                np.testing.assert_allclose(a[key], b[key], rtol=0, atol=0)
            self.assertNotAlmostEqual(a["test_chi2"], b["test_chi2"])

    def test_large_fixed_wave(self):
        data, options = pair()
        a = data["400"]
        a["y"] += wave(a, 75.0, 0.3, -18.75) @ np.array([4.0, 0, 0, -2.0])
        info, (s, _, _) = prepare((entry(data, options), 1))
        peak = SimpleNamespace(
            **info, grid_day=75.0, ecc=0.3, phase=0.25, limit_mas=reflex(75.0, 13.0, 50.0, 50.0)
        )
        out = measure(s, peak, 799)
        self.assertAlmostEqual(out["free_mas"], 4, delta=0.1)
        self.assertEqual(out["deletion_above"], out["groups"])
        self.assertTrue(out["gaussian_over"] and out["wild_over"])
        self.assertTrue(out["gaussian_lower_mas"] < out["free_mas"])


if __name__ == "__main__":
    unittest.main()
