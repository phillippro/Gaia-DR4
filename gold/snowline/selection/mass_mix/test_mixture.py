"""Numerical checks on the nested fits, sky holdouts and sensitivity summaries."""
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from components import INDEX, NOISE, OUTPUT, HERE, load
from concave import compile_solver, expand, gap, matrix, maximize, objective
from compare import CELLS, Survey, OPTIONS, MODELS
from resample import draws, compare
from tails import upper
from physical import design, likelihood
import sky


def table(k):
    return pd.read_table(OUTPUT / (k + ".tsv"), float_precision="round_trip")


class Optimization(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.solver = compile_solver(cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def example(self):
        r = np.random.default_rng(578)
        cells = np.repeat(CELLS, 8)
        # Outcome probabilities of four possible signals and no companion.
        q = r.dirichlet(np.ones(8), size=(12, 5)).transpose(0, 2, 1).reshape(-1, 5)
        return q, cells

    def test_known_fractions(self):
        b, c = self.example()
        for model in ("free", "absent", "by_mass"):
            a, d, l = matrix(b, c, model)
            x = np.linspace(1.0, 47.0, d.shape[1])
            p = a + d @ x
            fractions = expand(x, model)
            np.testing.assert_allclose(p, (b * fractions[c // 4]).sum(1))
            np.testing.assert_allclose(p.reshape(12, -1).sum(1), 1.0)
            for code in (None, self.solver):
                z = maximize(b, c, p * 2000, model, solver=code)
                np.testing.assert_allclose(z.fractions, fractions, atol=1.0e-7)
                self.assertLessEqual(z.gap, 2.0e-5)

    def test_boundary(self):
        b, c = self.example()
        q = np.array(
            [
                [0.04, 0.07, 0.0, 0.005, 0.885],
                [0.003, 0.009, 0.1, 0.005, 0.883],
                [0.0, 0.04, 0.0, 0.005, 0.955],
            ]
        )
        p = (b * q[c // 4]).sum(1)
        for code in (None, self.solver):
            z = maximize(b, c, p * 4000, solver=code)
            np.testing.assert_allclose(z.fractions, q, atol=1.0e-6)
            np.testing.assert_allclose(z.fractions.sum(1), 1.0)
            self.assertGreaterEqual(z.fractions.min(), 0.0)

    def test_upper_face(self):
        # Every selected outcome identifies its component in this limiting case.
        b = np.tile(np.eye(5), (12, 1))
        c = np.repeat(CELLS, 5)
        q = np.array([0.31, 0.39, 0.28, 0.02, 0.0])
        z = maximize(b, c, (b @ q) * 500.0)
        np.testing.assert_allclose(z.fractions, np.tile(q, (3, 1)), atol=1.0e-6)

    def test_gradient(self):
        b, c = self.example()
        a, d, l = matrix(b, c, "free")
        x = np.arange(1.0, 11.0)
        w = np.arange(len(c)) + 1.0
        v, f = objective(x, a, d, w)
        eps = np.eye(len(x)) * 0.001
        num = [(objective(x + t, a, d, w)[0] - objective(x - t, a, d, w)[0]) / 0.002 for t in eps]
        np.testing.assert_allclose(num, f, atol=2.0e-8)
        z = maximize(b, c, w)
        self.assertLessEqual(z.score + v, gap(x, -f, True) + 1.0e-9)

    def test_mc_endpoint(self):
        self.assertAlmostEqual(upper(0, 2048, 0.05), 1.0 - 0.05 ** (1.0 / 2048))
        self.assertEqual(upper(100, 100, 0.05), 1.0)
        self.assertRaises(ValueError, upper, -1, 10, 0.05)


class Saved(unittest.TestCase):
    def test_feasible(self):
        f = table("fractions")
        v = table("optima")
        self.assertEqual(len(f), 2 * len(OPTIONS) * len(MODELS) * 3 * 3)
        cols = ["smooth", "period", "linear", "radius", "twin", "empty"]
        self.assertTrue(f[cols].ge(-1.0e-10).all().all())
        np.testing.assert_allclose(f[cols].sum(1), 1.0, atol=1.0e-9)
        self.assertLessEqual(v.gap.max(), 2.0e-5)
        self.assertTrue(f[f.setting == "no_twins"].twin.eq(0.0).all())
        a = f[f.setting != "separate_twins"]
        self.assertTrue(a.groupby(["noise", "model", "setting", "fold"]).twin.nunique().eq(1).all())
        self.assertTrue(f[~f.model.isin(["line", "period_line"])].linear.eq(0.0).all())

    def test_training(self):
        a = table("cells")
        self.assertTrue(((a.fold == -1) | (a.cell % 2 != a.fold)).eq(a.train).all())
        np.testing.assert_allclose(a.total, a.counts + a.conditional, atol=2.0e-8)
        tests = a[a.train == 0].groupby(["model", "noise", "setting"])
        self.assertTrue(tests.stars.sum().eq(339385).all())
        self.assertTrue(tests.selected.sum().eq(448).all())
        self.assertTrue(tests.cell.nunique().eq(12).all())
        z = table("predictions")
        h = z[(z.model == "period_line") & (z.group == "all")]
        self.assertGreater(h[h["sample"] == "whole"].total.min(), -1.0e-4)
        self.assertLess(h[h["sample"] == "held_out"].total.abs().max(), 1.0)

    def test_leave_one_out(self):
        a = table("influence")
        self.assertEqual(len(a), 896)
        self.assertTrue(a.source_id.dtype.kind == "i")
        self.assertEqual(a.groupby("noise").source_id.nunique().to_list(), [448, 448])
        np.testing.assert_allclose(a.difference, a.omit - a.reference, atol=1.0e-9)
        np.testing.assert_allclose(a.difference, a.training_change - a.held_out, atol=1.0e-9)
        self.assertTrue((a[a.noise == "synthetic"].omit < 0.0).all())
        self.assertEqual((a[a.noise == "residual"].omit > 0.0).sum(), 65)

    def test_bootstrap(self):
        a = table("resamples")
        s = table("stability")
        q = table("predictions")
        self.assertEqual(len(a), 6146)
        self.assertLessEqual(a.gap.max(), 2.0e-5)
        self.assertFalse(a.duplicated(["draw", "sample", "noise"]).any())
        np.testing.assert_allclose(a.total, a.sky0 + a.sky1, atol=1.0e-8)
        for noise in NOISE:
            value = q[
                (q.noise == noise)
                & (q.model == "period_line")
                & (q.setting == "primary")
                & (q["sample"] == "held_out")
                & (q.group == "all")
            ].total.item()
            self.assertAlmostEqual(
                value, a[(a.noise == noise) & (a.draw == 0)].total.item(), delta=2.0e-5
            )
            for r in s[(s.noise == noise) & (s.quantity == "total")].itertuples():
                u = a[(a.noise == noise) & (a["sample"] == r.sample)].total
                self.assertEqual(len(u), 1024)
                self.assertAlmostEqual((u > 1.0e-8).mean(), r.positive)
                np.testing.assert_allclose(u.quantile([0.025, 0.5, 0.975]), [r.p025, r.p50, r.p975])

    def test_sensitivity(self):
        y = table("envelopes")
        self.assertEqual(len(y), 14)
        self.assertEqual(y.laws.sum(), 840)
        self.assertEqual(y.cases.sum(), 210)
        a = y[y.case.eq("survey") & y.height.eq(5.0)].sort_values("width")
        self.assertEqual(a.worst_count.tolist(), [3, 35, 195])
        self.assertEqual(a.below5_upper.tolist(), [14, 14, 8])
        self.assertEqual(a.upper.lt(0.05).tolist(), [True, True, False])


class SkySplits(unittest.TestCase):
    def test_region_geometry(self):
        h = table("sky_cells")
        self.assertEqual(len(h), 72)
        self.assertEqual(h.n.sum(), 339385)
        self.assertEqual(h.k.sum(), 448)
        self.assertEqual(h.schedules.sum(), 1536)
        self.assertGreater(h.schedules.min(), 0)
        np.testing.assert_allclose(h.n, h.regional_total, atol=1.0e-6)
        reference = pd.read_table(HERE.parent / "results/volume_parent_sky.tsv").set_index("sky")
        grouped = h.groupby("region")[["n", "schedules"]].sum()
        np.testing.assert_array_equal(grouped, reference[["eligible", "sampled"]])
        np.testing.assert_allclose(h.design_total.sum(), h.n.sum(), rtol=1.0e-10)

    def test_sky_partitions(self):
        v = table("sky_folds")
        s = table("sky_splits")
        c = table("sky_centres")
        sky.verify(v, s, c, OUTPUT)
        keys = ["noise", "weight", "split"]
        masks = set(map(sky.bitmask, sky.partitions()))
        self.assertEqual(len(masks), 462)
        self.assertEqual(len(masks & {4095 ^ k for k in masks}), 0)
        self.assertEqual({int(bin(k).count("1")) for k in masks}, {6})
        both = v[(v.scheme != "one_out") & (v.centre == "fixed")]
        g = both.groupby(keys)
        self.assertEqual(set(s.split), masks)
        self.assertTrue(g.held.sum().eq(4095).all())
        self.assertTrue(g.hits.sum().eq(448).all())
        self.assertTrue(g.stars.sum().eq(339385).all())
        np.testing.assert_allclose(
            g[list(sky.LABELS)].sum().sort_index(),
            s.set_index(keys).sort_index()[list(sky.LABELS)],
            rtol=0.0,
            atol=1.0e-8,
        )
        for noise in NOISE:
            for weight in sky.WEIGHTING:
                one = v[
                    (v.noise == noise)
                    & (v.weight == weight)
                    & (v.scheme == "one_out")
                    & (v.centre == "fixed")
                ]
                self.assertEqual(set(one.held), {1 << i for i in range(12)})

    def test_trained_common_centre(self):
        v = table("sky_folds")
        t = v[v.centre == "trained"]
        c = table("sky_centres")
        self.assertTrue((c.gap <= 2.00001e-5).all())
        self.assertTrue((v.gap <= 2.00001e-5).all())
        keys = ["noise", "weight", "scheme", "held"]
        self.assertTrue(c.groupby(keys + ["model"]).days.nunique().eq(8).all())
        for name, column in zip(sky.OVERLAP, ["first_period", "second_period"]):
            a = c[c.model == name].copy()
            a["loss"] = a.groupby(keys).train.transform("max") - a.train
            b = t.merge(a, on=keys, how="inner")
            chosen = b[np.isclose(b[column], b.days)]
            self.assertEqual(len(chosen), len(t))
            self.assertTrue((chosen.loss <= 1.0e-7).all())
        self.assertTrue((v.train_difference >= -4.1e-5).all())

    def test_sky_totals(self):
        s = table("sky_summary")
        v = table("sky_folds")
        b = table("sky_splits")
        self.assertEqual(len(s), len(sky.LABELS) * 2 * 2 * 5)
        for r in s.itertuples():
            if r.scheme == "halves":
                a = b[(b.noise == r.noise) & (b.weight == r.weight)][r.quantity]
                self.assertEqual(r.n, 462)
                np.testing.assert_allclose(
                    a.quantile([0.025, 0.5, 0.975]), [r.p025, r.median, r.p975], atol=1.0e-8
                )
                self.assertAlmostEqual((a > 1.0e-8).mean(), r.positive)
            else:
                a = v[
                    (v.noise == r.noise)
                    & (v.weight == r.weight)
                    & (v.scheme == r.scheme)
                    & (v.centre == r.centre)
                ]
                self.assertEqual(r.n, 1)
                self.assertAlmostEqual(a[r.quantity].sum(), r.mean, places=7)


@unittest.skipUnless(
    os.environ.get("SNOW_MIX_CACHE"), "Use reproduce_mix.py for numerical cache checks"
)
class Response(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.z = load(Path(os.environ["SNOW_MIX_CACHE"]))

    def test_identifiers(self):
        z = self.z
        self.assertEqual(len(np.unique(z["source"])), 448)
        self.assertEqual(z["source"].dtype.kind, "i")
        self.assertEqual(z["n"].sum(), 339385)
        np.testing.assert_array_equal(np.bincount(z["cell"]), z["k"])

    def test_previous_score(self):
        # Independently evaluate the older fixed grid for a smooth model.
        z = self.z
        v = INDEX["joint", "rising", 0.0]
        log = z["logs"][0]
        r = z["rate"][0].mean(1)
        data = (log[:, v][None, :], log[:, -2], log[:, -1])
        rates = (r[:, v][None, :], r[:, -2], r[:, -1])
        reference = likelihood("survey", data, z["cell"], z["n"], z["k"], rates, True)[:, 0]
        u, f = design("survey")
        s = Survey(z, log, r)
        for i in range(3):
            x = f[i, 21]
            p = np.array([x, u[i], 1.0 - x - u[i]])
            cols = [v, -2, -1]
            vals = np.log(s.design[:, cols] @ p)
            vals[: len(s.cell)] += s.shift
            actual = np.bincount(s.mass, weights=vals * s.count)
            np.testing.assert_allclose(actual, reference[:, i, 21], atol=1.0e-8)

    def test_no_leakage(self):
        z = self.z
        log = z["logs"][0].copy()
        rate = z["rate"][0].mean(1)
        opt = OPTIONS["primary"]
        a = Survey(z, log, rate).search(1, "period_line", opt)
        log[z["cell"] % 2 == 1, 0] += 1.0
        rate[CELLS % 2 == 1] *= 0.7
        b = Survey(z, log, rate).search(1, "period_line", opt)
        np.testing.assert_allclose(a[0].fractions, b[0].fractions, atol=1.0e-10)
        self.assertEqual(a[1:], b[1:])

    def test_spatial_holdout(self):
        # Perturb both types of inputs in the held-out regions. Every
        # candidate training score must stay fixed, including all centres.
        z = self.z
        pad = np.tile(sky.PRIMARY, 8)
        logs = np.column_stack((z["logs"][0], z["logs"][0][:, pad]))
        rates = z["rate"][0].mean(1)
        rates = np.column_stack((rates, rates[:, pad]))
        np.testing.assert_array_equal(sky.period_design(logs, 0), z["logs"][0])
        with tempfile.TemporaryDirectory() as tmp:
            solver = compile_solver(tmp)
            a = sky.fit_fold(z, logs, rates, 0, True, solver)
            logs[z["cell"] % 2 == 0, : -len(sky.SPEC)] += 1.25
            rates[CELLS % 2 == 0] *= 0.72
            b = sky.fit_fold(z, logs, rates, 0, True, solver)
        np.testing.assert_allclose(
            [v["train"] for v in a[2]], [v["train"] for v in b[2]], rtol=0.0, atol=1.0e-8
        )
        self.assertEqual(len(a[2]), 16)
        self.assertEqual(a[1]["first_period"], b[1]["first_period"])

    def test_accelerated_search(self):
        z = self.z
        with tempfile.TemporaryDirectory() as work:
            compiled = compile_solver(work)
            wt, n = draws(z, 5)
            np.testing.assert_allclose(wt.sum(1), 1.0)
            r = np.einsum("ij,ijz->iz", wt, z["rate"][0])
            survey = Survey(z, z["logs"][0], r, n)
            a, b = compare(survey), compare(survey, compiled)
            for key in ("total", "count", "conditional", "low", "mid", "high"):
                self.assertAlmostEqual(a[key], b[key], delta=2.0e-5)


if __name__ == "__main__":
    unittest.main()
