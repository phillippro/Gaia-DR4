"""Offline checks of scope, fitted transfers, simulation calibration and DP identities."""
import ctypes
from hashlib import sha256
from itertools import product
import os
import unittest

import numpy as np
import pandas as pd

import audit
import conditional
import drift
import fields
import model
import native
import peaks
import power
import scaling
from audit import INPUT, MJ, band, P0
from frames import sky, unit


class DataChecks(unittest.TestCase):
    def test_denominators(self):
        a = pd.read_csv(INPUT / "field.csv.gz")
        b = pd.read_csv(INPUT / "validation_hosts.csv.gz")
        self.assertEqual((len(a), len(b)), (735, 564))
        self.assertFalse(a.source_id.isin(b.source_id).any())
        self.assertEqual((a.admitted.sum(), b.admitted.sum()), (52, 49))
        self.assertEqual((a.admitted.eq(0).sum(), b.admitted.eq(0).sum()), (683, 515))
        self.assertEqual(a.region.nunique() + b.region.nunique(), 17)
        x = audit.frame()
        self.assertEqual(
            x.groupby("design").size().to_dict(), dict(hip=1164, field=1299, target=461)
        )
        self.assertEqual(x.source_id.dtype, np.dtype("int64"))
        self.assertEqual(x.donor_id.dtype, np.dtype("int64"))

    def test_transits(self):
        h = audit.frame(proxy=True)
        with np.load(INPUT / "transits.npz", allow_pickle=False) as packed:
            a = dict(packed)
            self.assertTrue(np.array_equal(np.diff(a["offsets"]), h.n))
            self.assertTrue(np.all(a["sigma"] > 0))
            self.assertEqual(len(a["transit_id"]), h.n.sum())
            self.assertEqual(a["transit_id"].dtype, np.dtype("int64"))
            direct = np.repeat(h.design.eq("hip").to_numpy(), h.n)
            self.assertTrue(np.isfinite(a["y"][direct]).all())
            self.assertTrue(np.isnan(a["y"][~direct]).all())
            self.assertTrue(
                np.array_equal(h[h.design.eq("hip")].source_id, h[h.design.eq("hip")].donor_id)
            )
            for first, last in zip(a["offsets"][:-1], a["offsets"][1:]):
                self.assertTrue(np.all(np.diff(a["t"][first:last]) >= 0))
                self.assertEqual(len(np.unique(a["transit_id"][first:last])), last - first)

    def test_sky(self):
        # Four directions in the independent DR4 sample.
        import gzip, json

        with gzip.open(INPUT / "checks/SB.json.gz") as f:
            check = json.load(f)
        xyz = sky([int(i) for i in check])
        reference = unit(
            [v["metadata"]["ra"] for v in check.values()],
            [v["metadata"]["dec"] for v in check.values()],
        )
        self.assertLess(np.max(np.degrees(np.linalg.norm(xyz - reference, axis=1))), 0.03)

    def test_actual_refits(self):
        a = pd.read_csv(INPUT / "checks/refit_check.tsv", sep="\t")
        self.assertEqual(len(a), 38)
        self.assertTrue(a.published.eq(a.admitted).all())
        self.assertEqual(a.ref_bits.count(), 6)
        self.assertTrue(a.loc[a.ref_bits.notna(), "refit_bits"].eq(4).all())
        self.assertLess(a.relative_error.abs().max(), 1.0e-5)
        z = audit.checked("real").merge(
            pd.read_csv(INPUT / "hip_reference.tsv", sep="\t"),
            on="source_id",
            suffixes=("", "_ref"),
            validate="one_to_one",
        )
        self.assertTrue(z.published.eq(z.admitted).all())
        self.assertEqual(z.admitted.sum(), 66)
        self.assertTrue((z.bits[z.admitted] == z.flag_bits[z.admitted]).all())
        self.assertLess((z.period_days / z.period_days_ref - 1.0).abs().max(), 1.0e-5)

    def test_real_inputs(self):
        x = audit.observed()
        self.assertEqual(x.in_gold.sum(), 204)
        self.assertEqual(x.fit_band.eq("centre").sum(), 256)
        self.assertEqual(x[x.group == "high"].fit_band.eq("outer").sum(), 0)
        self.assertAlmostEqual(peaks.observations(), 1.026, delta=0.002)
        self.assertTrue(
            np.array_equal(model.observed_counts(True).sum(axis=1), [105, 105, 82, 81, 44, 44])
        )
        self.assertTrue(np.array_equal(model.observed_counts(False).sum(axis=1), audit.COUNTS))

    def test_field_evidence(self):
        x = fields.combined()
        self.assertEqual(len(x), 13463)
        z = x[x.group.eq("high") & x.band.eq("outer")]
        self.assertEqual(len(z), 812)
        self.assertEqual(z.full.sum(), 396)
        self.assertEqual((z.empirical_det.astype(bool) & z.empirical_hit.gt(0)).sum(), 1)
        self.assertEqual(z.empirical_det.sum(), 24)
        self.assertEqual(z[z.cohort.eq("0.5")].empirical_det.sum(), 2)

    def test_frozen_input_digests(self):
        path = INPUT / "SHA256SUMS"
        if not path.exists():
            self.skipTest("Run the complete archive audit after the fits")
        for line in path.read_text().splitlines():
            h, name = line.split("  ")
            self.assertEqual(sha256((INPUT / name).read_bytes()).hexdigest(), h, name)


class PhysicalModel(unittest.TestCase):
    def test_band(self):
        m = np.array([0.6, 0.8, 1.0, 1.2, 1.4])
        j = 12.0
        p = P0 * np.sqrt(m ** 3 / (m + j / MJ))
        np.testing.assert_allclose(audit.log_radius(p, m, j), np.log10(m), atol=1.0e-14)
        self.assertEqual(
            band(p * 10 ** (1.5 * np.arange(-0.3, 0.31, 0.15)), m, j).tolist(), list(audit.BANDS)
        )

    def test_grid_and_twins(self):
        for v in ("target", "hip", "field"):
            x = native.draw_grid(409827879626601472, v, 2)
            self.assertEqual(x.shape, (16, 9))
            self.assertTrue(np.array_equal(native.draw_grid(409827879626601472, v, 2), x))
            self.assertFalse(np.array_equal(native.draw_grid(409827879626601472, v, 3), x))
            self.assertAlmostEqual(x[:, -1].sum(), np.log(80.0) * np.log(25.0))
            self.assertEqual(np.sum((x[:, 2] >= 5) & (x[:, 2] < 20)), 12)
            self.assertTrue((np.abs(x[:, 7]) <= 1).all())
        t = native.draw_grid(1, "twins", 0)
        self.assertTrue(np.all((t[:, 2] >= 0.96) & (t[:, 2] < 1)))
        self.assertAlmostEqual(t[:, -1].sum(), np.log(80.0))
        u, v, f = native.twin_masses(1.0, 1.0)
        self.assertAlmostEqual(u ** 4 + v ** 4, 1.0)
        self.assertAlmostEqual(v / (u + v) - f / (1 + f), 0.0)

    def test_mass_function(self):
        for star, comp in product((0.6, 0.85, 1.4), (0.01, 1.0, 5.0, 18.0, 50.0, 1000.0, 5000.0)):
            z = comp / MJ
            self.assertAlmostEqual(native.dark_mass(z ** 3 / (star + z) ** 2, star), comp, places=9)
        self.assertTrue(np.isnan(native.dark_mass(-0.01, 1.0)))

    def test_correlated_mass_change(self):
        a, b, c, summary = scaling.mass_swap()
        self.assertEqual((len(a), len(b), len(c)), (204, 204, 208))

        def fm(x):
            m = x.mass_mj / MJ
            return m ** 3 / (m + x.host_msun) ** 2

        np.testing.assert_allclose(fm(a), fm(b), rtol=1e-13)
        self.assertEqual(summary[-1]["gain"], 5)
        self.assertEqual(summary[-1]["lost"], 1)

    def test_mode_and_gradient(self):
        a = audit.observed()
        x, y = scaling.xy(a)
        ab = np.array([0.65, 0.28])
        f, g = scaling.objective(ab, x, y)
        for i in range(2):
            step = np.eye(2)[i] * 1.0e-6
            estimate = (
                scaling.objective(ab + step, x, y)[0] - scaling.objective(ab - step, x, y)[0]
            ) / (2.0e-6)
            self.assertAlmostEqual(estimate, g[i], places=6)
        fit, _ = scaling.point(a)
        self.assertAlmostEqual(fit[0], 0.355, delta=0.001)
        self.assertAlmostEqual(10 ** fit[1], 2.459, delta=0.002)
        trial = scaling.align(x, y, np.ones((1, len(x))), fit)
        np.testing.assert_allclose(trial[0, :2], fit, atol=1.0e-5)
        for slope in (0.0, 1.0 / 3, 1.0, 2.0):
            v, score = drift.fit(x, 0.41 + slope * x, np.ones(len(x)))
            np.testing.assert_allclose(v, [slope, 0.41], atol=1.0e-6)
            self.assertAlmostEqual(score, 1.0)

    def test_weight_priors(self):
        for h in (0.7, 1.2):
            m = np.geomspace(2.0, 50.0, 2001)
            e = np.linspace(0.0, 0.9, 2001)
            w = model.nuisance(m, h, e, "knee")
            self.assertAlmostEqual(np.trapz(w, np.log(m)), np.log(25), places=5)
            w = model.nuisance(m * 0.0 + 8.0, h, e, "ecc")
            self.assertAlmostEqual(np.trapz(w, e), 0.9, places=5)

    def test_replay_phase(self):
        import importlib.util

        if not importlib.util.find_spec("gaiamock"):
            self.skipTest("Only needed for native fits")
        native.start()
        j = audit.frame().query("design=='field'").star.iloc[0]
        s, a = native.data(j)
        trial = native.STATE["pilot"][s.source_id]
        geo = native.replay_geometry(s.source_id, trial)
        for row in geo[:5]:
            _, P, m, e, phi, om, node, ci, _ = row
            supplied = native.injected(s, a, row, "replay")
            M = (2 * np.pi * a["t"] * 365.25 / P + phi) % (2 * np.pi)
            E = np.full_like(M, np.pi)
            for _ in range(18):
                E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
            X, Y = np.cos(E) - e, np.sqrt(1.0 - e * e) * np.sin(E)
            u = np.cos(om) * X - np.sin(om) * Y
            v = ci * (np.sin(om) * X + np.cos(om) * Y)
            m2 = m * 0.00095459423
            amp = (
                1000.0
                / s.distance_pc
                * np.cbrt((s.host_msun + m2) * (P / 365.25) ** 2)
                * m2
                / (s.host_msun + m2)
            )
            expected = amp * (
                np.cos(a["psi"]) * (np.cos(node) * u - np.sin(node) * v)
                + np.sin(a["psi"]) * (np.sin(node) * u + np.cos(node) * v)
            )
            np.testing.assert_allclose(supplied, expected, rtol=1.0e-6, atol=1.0e-8)


class Conditional(unittest.TestCase):
    def test_recursion_and_draws(self):
        # Exhaust all 3^5 assignments for a deliberately asymmetric toy model.
        p = np.array([[0.65, 0.25], [0.25, 0.45], [0.1, 0.30]])
        r = np.array([2, 2, 1])
        c = np.array([2, 3])
        order = np.repeat(np.arange(2), c)
        probs = np.zeros(3)
        for assignment in product(range(3), repeat=len(order)):
            if np.array_equal(np.bincount(assignment, minlength=3), r):
                probs[sum(i == 0 for i in assignment[:2])] += np.prod(p[list(assignment), order])
        self.assertAlmostEqual(probs.sum(), conditional.coeffs(p[None], r, c)[0], places=13)
        for q in [p, conditional.tilt(p, r, c)[0]]:
            sample = conditional.backwards(q, r, c, np.random.default_rng(5121), 50000)
            np.testing.assert_allclose(
                np.bincount(sample[:, 0, 0]) / len(sample), probs / probs.sum(), atol=0.008
            )
        if os.getenv("MARGIN_LIB"):
            lib = ctypes.CDLL(os.environ["MARGIN_LIB"])
            z = conditional.coeffs(np.stack([p, q]), r, c, lib)
            np.testing.assert_allclose(z, conditional.coeffs(np.stack([p, q]), r, c), rtol=1e-13)

    def test_nuisance_invariance(self):
        rng = np.random.default_rng(502)
        p = rng.uniform(0.1, 1.0, (5, 3, 9))
        c = np.array([0, 15, 18, 38, 47, 69, 35, 8, 1])
        r = np.array([105, 82, 44])
        scaled = p * np.exp(rng.normal(size=(5, 3, 1))) * np.exp(rng.normal(size=(5, 1, 9)))
        q = conditional.tilt(p, r, c)
        np.testing.assert_allclose(q, conditional.tilt(scaled, r, c), rtol=1e-9)
        if os.getenv("MARGIN_LIB"):
            lib = ctypes.CDLL(os.environ["MARGIN_LIB"])
            np.testing.assert_allclose(
                conditional.coeffs(q, r, c, lib), conditional.coeffs(q, r, c), rtol=1e-12
            )

    def test_grid_is_normalized(self):
        rng = np.random.default_rng(105)
        n = 300
        p = np.exp(rng.uniform(np.log(110), np.log(5000), n))
        d = pd.DataFrame(
            dict(
                host_msun=np.repeat([0.7, 0.9, 1.1], 100),
                true_mj=np.full(n, 8.0),
                true_e=rng.random(n) * 0.9,
                true_days=p,
                stratum=np.repeat(np.arange(3), 100),
                period_days=p,
                area=rng.random(n) + 0.1,
            )
        )
        r = model.Response(d)
        engine = power.Search(r)
        self.assertEqual(len(engine.p), 4036)
        for label in ("flat", "linear_x2", "period_1400_x5", "radius_x2"):
            law = model.LAW[label]
            m = engine.meta
            i = m.family.eq(law.family) & m.trend.eq(law.trend) & m.strength.eq(law.strength)
            if law.strength:
                i &= m.centre.eq(law.centre) & m.width.eq(law.width)
            self.assertEqual(i.sum(), 1)
            np.testing.assert_allclose(
                engine.p[i.to_numpy()][0].reshape(3, -1), conditional.smoothed(r, law), rtol=1.0e-11
            )
        q = r.prob(model.LAW["linear_x2"])
        sample = model.draw_surveys(rng, q, audit.COUNTS, 25)
        self.assertTrue(np.all(sample.reshape(25, 3, 9).sum(axis=2) == audit.COUNTS))
        s = engine.score(sample)
        self.assertTrue(np.all(s["moving"] >= s["linear"] - 1.0e-10))
        self.assertTrue(np.all(s["deviance"] >= -1.0e-9))


class VolumeDesign(unittest.TestCase):
    def test_partition(self):
        import volume
        import re

        for face in range(12):
            for n in (1, 4, 8, 16):
                bounds = [
                    tuple(map(int, re.findall(r"source_id [<>=]+ (\d+)", volume.where(face, i, n))))
                    for i in range(n)
                ]
                self.assertEqual(bounds[0][0], face << 59)
                self.assertEqual(bounds[-1][1], (face + 1) << 59)
                self.assertTrue(all(x[1] == y[0] for x, y in zip(bounds, bounds[1:])))
        lines = [volume.COLUMNS.encode(), b"1536,8,8,1,12,1.3,0,", b"2891,12,10,2,11,0.8,1,0.0"]
        self.assertTrue(volume.complete(lines, 2))
        self.assertFalse(volume.complete(lines[:2], 2))
        self.assertFalse(volume.complete(lines + [lines[-1]], 3))
        self.assertFalse(volume.complete(lines + [b"3172,0,2"], 3))

    def test_integral(self):
        import volume_rates as vr

        v, w = np.polynomial.legendre.leggauss(100)
        u, q = np.polynomial.legendre.leggauss(34)
        for name in vr.CASES:
            law = model.LAW[name]
            lo, hi = (5.0, 20.0) if law.prior == "main" else (2.0, 50.0)
            p, m = np.meshgrid(
                100.0 * np.exp(vr.LOG_P * (v + 1.0) / 2.0),
                lo * np.exp(np.log(hi / lo) * (u + 1.0) / 2.0),
            )
            area = np.outer(q, w) * vr.LOG_P * np.log(hi / lo) / 4.0
            for mass in (0.61, 1.39):
                d = pd.DataFrame(
                    dict(
                        host_msun=mass,
                        true_mj=m.ravel(),
                        true_days=p.ravel(),
                        true_e=0.1,
                        stratum=0,
                        period_days=p.ravel(),
                        area=area.ravel(),
                    )
                )
                val = model.Response(d, 1).weight(law).sum()
                self.assertAlmostEqual(val, vr.normalization([mass], law)[0], places=8)

    def test_binomial(self):
        import volume_rates as vr
        from scipy.optimize import minimize_scalar

        n = np.array([2500, 3600, 1800, 1780])
        k = np.array([9, 18, 6, 3])
        b = np.array([0.0003, 0.0001, 0.0004, 0.0002])
        s = np.array([0.09, 0.14, 0.13, 0.06])
        t = np.array([0.11, 0.05, 0.18, 0.08])
        for u in (0.0, 0.005):

            def dev(z):
                return vr.deviance(k, n, vr.predicted(z, b, s, t, u)).sum()

            fitted = vr.maximize(k, n, b, s, t, u)
            check = minimize_scalar(
                dev, method="bounded", bounds=(0.0, 1.0 - u), options={"xatol": 1.0e-12}
            )
            self.assertAlmostEqual(fitted, check.x, places=6)
            f = vr.maximize(np.stack([k, k * 0, n]), n, b, s, t, u)
            np.testing.assert_allclose(f, [fitted, 0.0, 1.0 - u])
        np.testing.assert_allclose(vr.deviance(k, n, k / n), 0.0, atol=1.0e-11)
        self.assertEqual(vr.deviance(0, 100, 0.0), 0.0)
        self.assertEqual(vr.deviance(100, 100, 1.0), 0.0)


if __name__ == "__main__":
    unittest.main()
