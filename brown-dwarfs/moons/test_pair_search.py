"""Synthetic checks of joint and relative astrometry using a shared scan schedule."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import joint_shapes
import relative
import resolved
from eccentric import SHAPES
from epochs import EPOCH, blocks, design
from search import reflex, wave
from survey import NOISE, draw
from test_moons import mock


def pair():
    rng = np.random.default_rng(172)
    a = mock(92)
    a["transit_id"] = [str(100 + i) for i in a.index]
    a["source_id"] = "400"
    a["y"] = design(a) @ np.array([0.1, 0.2, 1.5, 2.0, 42.0, 0.4, 0.8, 1.1]) + rng.normal(
        0, 0.03, len(a)
    )
    b = a.copy()
    b["source_id"] = "300"
    b["transit_id"] = [str(400 + i) for i in b.index]
    b["colour"] = rng.normal(size=len(b))
    b["y"] = design(b) @ np.array([3.0, 1.1, 1.2, -3.0, 42.0, 0.2, -0.5, 1.3]) + rng.normal(
        0, 0.03, len(a)
    )
    return {"400": a, "300": b}, {"300": (2, None), "400": (2, None)}


def entry(frames, options, sid="400", par=50):
    ref = "300" if sid == "400" else "400"
    star = dict(
        source_id=sid,
        companion_id=ref,
        name="fixture " + sid,
        host_mj=50.0,
        parallax_mas=par,
        formal_pair=True,
        tier="test",
    )
    return (None, star, frames, options, 17)


class PairSearchTests(unittest.TestCase):
    def test_pair_direction(self):
        frames, opt = pair()
        a = entry(frames, opt)
        b = entry(frames, opt, "300", 49)
        for jobs in ([a, b], [b, a]):
            [(selected, n)] = list(relative.distinct(jobs))
            self.assertEqual(selected[1]["source_id"], "400")
            self.assertEqual(n, 2)
        frames["400"]["y"] = 1.0e6
        [(selected, _)] = list(relative.distinct([a, entry(frames, opt, "300")]))
        self.assertEqual(selected[1]["source_id"], "300")
        with self.assertRaises(ValueError):
            list(relative.distinct([a, a]))

    def test_cancellation_and_identifiability(self):
        frames, opt = pair()
        a, b = frames["400"], frames["300"]
        p, e, ph = 93.0, 0.6, 0.75
        signal = wave(a, p, e, -ph * p) @ np.array([2.5, 0.4, 0.7, -1.0])
        info, (base, _, _) = relative.prepare((entry(frames, opt), 2))
        a["y"] += signal
        b["y"] += signal
        _, (same, _, _) = relative.prepare((entry(frames, opt), 2))
        np.testing.assert_allclose(base.z, same.z, atol=1e-11)
        b["y"] -= signal
        _, (target, x, y) = relative.prepare((entry(frames, opt), 2))
        _, (other, _, _) = relative.prepare((entry(frames, opt, "300"), 2))
        fit = target.fixed(p, e, -ph * p)
        self.assertEqual(info["matched"], len(a))
        self.assertGreater(fit["score"], 80.0)
        self.assertAlmostEqual(fit["score"], other.fixed(p, e, -ph * p)["score"], places=9)
        np.testing.assert_allclose(target.z, -other.z, atol=1.0e-10)
        np.testing.assert_allclose(
            target.z - base.z, target.resid(signal / target.sigma), atol=1.0e-10
        )
        visits = relative.visit_table(target, x, y, blocks(target.t))
        np.testing.assert_allclose(visits.null_residual_mas, target.z * target.sigma)
        np.testing.assert_allclose(visits.correction_mas, 0.0, atol=1.0e-11)

    def test_no_held_out_reference(self):
        from pair_followup import correct_fold

        frames, opt = pair()
        # A small time difference makes the fitted correction nonzero.
        frames["300"]["day"] += 0.00015
        a, b, _ = resolved.unambiguous(frames["400"], frames["300"])
        keep = np.ones(len(a), bool)
        keep[20:40] = False
        data, n = correct_fold(frames, opt, "400", "300", a, b, keep)
        frames["300"].loc[~keep, "y"] += 1.0e6
        a2, b2, _ = resolved.unambiguous(frames["400"], frames["300"])
        altered, m = correct_fold(frames, opt, "400", "300", a2, b2, keep)
        self.assertEqual(n, m)
        self.assertLessEqual(n, keep.sum())
        np.testing.assert_array_equal(data.y[keep], altered.y[keep])
        np.testing.assert_allclose(data.y[~keep] - altered.y[~keep], 1.0e6)

    def test_sparse_and_shifted_visits(self):
        frames, opt = pair()
        b = frames["300"]
        b.loc[:4, "day"] += 65.0 / 86400
        b.loc[5:, "day"] += 17.0 / 86400
        info, (s, a, b) = relative.prepare((entry(frames, opt), 1))
        self.assertEqual(info["matched"], 87)
        self.assertAlmostEqual(info["max_gap_seconds"], 17.0, places=6)
        np.testing.assert_allclose(s.sigma, np.hypot(a.sigma, b.sigma))
        frames["300"] = b.iloc[:19]
        info, series = relative.prepare((entry(frames, opt), 1))
        self.assertIsNone(series)
        self.assertEqual(info["diff_status"], "sparse")

    def test_eccentric_joint_bank(self):
        frames, opt = pair()
        p, e, ph = 97.0, 0.6, 0.75
        coeff = np.array([1.15, 0.3, 0.2, -0.6])
        a = frames["400"]
        a["y"] += wave(a, p, e, -p * ph) @ coeff
        s, _ = resolved.stack(frames, opt, "400")
        reverse, _ = resolved.stack(frames, opt, "300")
        np.testing.assert_array_equal(s.z, reverse.z)
        labels = blocks(s.t)
        group = (300, labels, int(labels[-1] + 1))
        for law in NOISE:
            np.testing.assert_array_equal(
                draw(s, "300", group, law, 17), draw(reverse, "300", group, law, 17)
            )
        s.build(1 / np.array([127.0, p, 68.0, 33.0]))
        limits = reflex(s.period, 13.0, 50.0, 100.0)
        with TemporaryDirectory() as root:
            fits, maxima = joint_shapes.bank(Path(root), "300", s, group, 17, limits)
            restored, again = joint_shapes.bank(Path(root), "300", s, group, 17, limits)
            np.testing.assert_array_equal(fits, restored)
            for law in NOISE:
                np.testing.assert_array_equal(maxima[law], again[law])
        index = fits[:, 2].argmax()
        self.assertEqual(SHAPES[index], (e, ph))
        self.assertEqual(int(fits[index, 0]), 1)
        self.assertAlmostEqual(fits[index, 2], s.fixed(p, e, -ph * p)["score"], places=7)
        np.testing.assert_allclose(fits[index, 5:9], coeff, atol=0.035)


class IndependentVerification(unittest.TestCase):
    def test_upper_bounds_with_zero_rows(self):
        from orbit_limit import arbitrary_signal_bound
        from pair_bounds import active, bound_rows
        from search import score

        frames, options = pair()
        s, _ = resolved.stack(frames, options, "400")
        view = active(s)
        self.assertEqual(len(s.t), 2 * len(view.t))
        np.testing.assert_allclose(view.t, frames["400"].day.to_numpy() - EPOCH)
        row = next(bound_rows(s, 50.0, 35.0))
        delta = reflex(1.0, 1.0, 50.0, 35.0)
        for e in (0.0, 0.53, 0.93):
            for p in (0.512, 0.993, 1.0):
                # Inject with the independent bisection solver. The unwrapped
                # short-arc Newton helper can stall at sub-day periods.
                w = (
                    resolved.shape(s.data, (p, e, 0.167))
                    @ np.array([1.0, 0.0, 0.0, 0.86])
                    * reflex(p, 1.0, 50.0, 35.0)
                )
                proj = s.resid(w / s.sigma)
                gain = max(0.0, 2.0 * abs(proj @ s.z) - proj @ proj)
                upper = row["Jupiter_circular" if e == 0.0 else "Jupiter_any"]
                self.assertLessEqual(score(gain / s.chi, s.df0), upper + 1.0e-8)
                self.assertLessEqual(gain, arbitrary_signal_bound(s, delta) + 1.0e-7)

    def test_orbit_certificates(self):
        from eccentric import ellipse
        from long_sensitivity import WINDOWS
        from orbit_limit import best_fit
        from search import score
        from verify_pairs import run_checks

        frames, opt = pair()
        frames["400"]["y"] += wave(frames["400"], 360.0, 0.6, 45.0) @ np.array(
            [1.3, -0.9, -1.0, 0.25]
        )
        _, (s, _, _) = relative.prepare((entry(frames, opt), 1))
        rows = []
        span = np.ptp(s.t)
        for window in WINDOWS:
            resolved.grid(s, span, window)
            limit = reflex(s.period, 8.0, 60.0, 13.0)
            for e, ph in SHAPES:
                j, gain, c, _ = best_fit(s, limit, ellipse(s, e, ph))
                rows.append(
                    dict(
                        grid_day=format(s.period[j], ".10g"),
                        grid_size=len(limit),
                        window=window,
                        ecc=e,
                        phase=ph,
                        gain=gain,
                        limit_mas=format(limit[j], ".10g"),
                        score=score(gain / s.chi, s.df0),
                        **{k: format(x, ".10g") for k, x in zip("AFBG", c)}
                    )
                )
        self.assertLess(run_checks(s, span, rows), 1.0e-5)
        rows[4]["A"] = float(rows[4]["A"]) + 0.5
        with self.assertRaises(AssertionError):
            run_checks(s, span, rows)


class AttributionTests(unittest.TestCase):
    def test_fit_never_sees_test_values(self):
        from attribution import predict_one, search_bank

        a = pair()[0]["400"]
        x = design(a)
        n = len(a)
        sig = a.sigma.to_numpy()
        keep = np.arange(n) % 4 != 0
        bank = search_bank(a, np.ptp(a.day))
        k = 1235
        amp = np.array([2.2, -1.1, -0.4, 2.6])
        y = x @ np.arange(x.shape[1]) + bank[0][k] @ amp
        f1, r0, r1 = predict_one(x, y, sig, bank, keep)
        y[~keep] += 1000
        f2, r2, r3 = predict_one(x, y, sig, bank, keep)
        self.assertEqual(f1, f2)
        self.assertEqual((f1["grid_day"], f1["ecc"], f1["phase"]), bank[1][k])
        np.testing.assert_allclose([f1[k] for k in "AFBG"], amp, atol=1.0e-10)
        np.testing.assert_allclose(r1, 0.0, atol=2.0e-10)
        np.testing.assert_allclose(r3 - r1, 1000 * (~keep), atol=2.0e-10)
        np.testing.assert_allclose(r2 - r0, 1000 * (~keep), atol=2.0e-10)

    def test_component_swap_and_group_boundaries(self):
        from attribution import schedule, summarize_errors

        a, b, c, d = np.array([[1.2, 4.1], [-0.3, 0.6], [0.2, 1.3], [0.7, -0.22]])
        sig = np.array([0.3, 1.2])
        f = summarize_errors([a, b, c, d], sig)
        g = summarize_errors([c, d, a, b], sig)
        self.assertEqual(f["reference"], g["target"])
        self.assertEqual(f["target"], g["reference"])
        self.assertEqual(f["null"], g["null"])
        self.assertEqual(f["both"], g["both"])
        frames, _ = pair()
        for key, t in (("400", [0.0, 10.0, 25.0]), ("300", [0.0001, 6.0, 10.0001, 25.00003])):
            frames[key] = frames[key].iloc[: len(t)].assign(day=t)
        x, y = schedule(frames, "400", "300")
        np.testing.assert_array_equal(x, [0, 0, 1])
        np.testing.assert_array_equal(y, [0, 0, 0, 1])


if __name__ == "__main__":
    unittest.main()
