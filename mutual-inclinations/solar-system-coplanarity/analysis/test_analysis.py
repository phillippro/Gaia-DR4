"""Independent geometry, leave-one-out, projection and regression checks."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from analyze import primary_pairs, select
from geometry import angle, benchmark
from inference import Model, fit, posterior
from inputs import HERE, ROOT, pairs, transits, verify


class GeometryTests(unittest.TestCase):
    def test_solar_reference(self):
        g = benchmark().dropna()
        self.assertEqual(len(g), 14)
        np.testing.assert_allclose(g.angle_deg, g.archived_deg, atol=5.01e-7, rtol=0)

    def test_small_and_retrograde(self):
        u = np.array([1.0, 0.0, 0.0])
        self.assertAlmostEqual(angle(u, -u), 180)
        self.assertAlmostEqual(
            angle(u, u + np.array([0.0, 1.0e-10, 0.0])), np.degrees(1.0e-10), places=15
        )

    def test_node_integration(self):
        # Directly average a 3-D Fisher density over the missing sky node.
        b = 3.36
        x, pdf = transits.sky(b)
        index = np.argmin(abs(transits.GRID - np.log(12.0)))
        k = np.deg2rad(np.exp(transits.GRID[index])) ** -2
        az = np.arange(4096) * (2 * np.pi / 4096)
        selected = [507, 850, 1000, 1234]
        lat = np.deg2rad(x[selected, None])
        inner = np.deg2rad(b)
        dot = np.sin(lat) * np.sin(inner) + np.cos(lat) * np.cos(inner) * np.cos(az)
        density = k * np.mean(np.exp(k * (dot - 1)), axis=1) / -np.expm1(-2 * k)
        expected = density * np.cos(lat[:, 0]) * np.pi / 180
        np.testing.assert_allclose(pdf[index, selected], expected, rtol=1e-11)
        np.testing.assert_allclose(pdf.sum(axis=1) * 0.1, 1, atol=1.0e-6)

    def test_folded_minimum_keeps_both_solutions(self):
        actual = transits.curve(2, 5, 4, True)
        expected = np.logaddexp(transits.curve(6, 5, 4, False), transits.curve(2, 5, 4, False))
        np.testing.assert_allclose(actual, expected, atol=1e-12)


class InferenceTests(unittest.TestCase):
    def test_exact_host_deletion(self):
        prior = np.array([0.1, 0.7, 0.2])
        x = np.log([[0.2, 0.05, 0.8], [0.1, 0.6, 0.2], [0.9, 0.1, 0.65]])
        p, info, loo = fit(np.log(prior), lambda: iter(x))
        self.assertAlmostEqual(p.sum(), 1)
        self.assertGreater(info["kl_nats"], 0)
        for j in range(len(x)):
            train = np.delete(x, j, axis=0).sum(axis=0)
            log_w = np.log(prior) + train
            self.assertAlmostEqual(loo[j], logsumexp(log_w + x[j]) - logsumexp(log_w))

    def test_uninformative(self):
        p0 = np.array([0.3, 0.7])
        p, info = posterior(np.log(p0), np.array([-2000.0, -2000.0]))
        np.testing.assert_allclose(p, p0)
        self.assertAlmostEqual(info["kl_nats"], 0)

    def test_quadrature_priors_and_label_symmetry(self):
        edges = np.geomspace(0.1, 60, 31)
        for name in ["Rayleigh", "Mixture", "Cold"]:
            m = Model(name, edges, (1.25, 10.0))
            for prior in ["flat", "log"]:
                p = np.exp(m.log_prior(prior))
                self.assertAlmostEqual(p.sum(), 1)
                if name == "Rayleigh":
                    continue
                self.assertAlmostEqual(p @ m.combine(np.ones(len(m.width))), 1)
                if name == "Mixture":
                    a = Model("Rayleigh", edges, (1.25,))
                    expected = np.exp(a.log_prior(prior)) @ a.values[1.25][0]
                    self.assertAlmostEqual(p @ m.values[1.25][0], expected)
                else:
                    self.assertTrue(np.all(m.width[m.i] < 2))
                    self.assertTrue(np.all(m.width[m.j] > 5))

    def test_synthetic_population_recovery(self):
        # Deterministic Rayleigh quantiles with narrow synthetic measurements.
        x, b, _, _ = pairs.normal_grid()
        s = 8.0
        data = s * np.sqrt(-2 * np.log((np.arange(80) + 0.5) / 80))
        model = Model("Rayleigh", np.geomspace(0.1, 60, 141), (5.0,))
        ll = np.exp(-0.5 * ((x[None, :] - data[:, None]) / 0.3) ** 2)
        iv, _, _ = model.evaluate(model.basis(b, ll), "flat")
        truth = pairs.cdf("Rayleigh", 5.0, s)
        self.assertLess(iv[0]["F025"], truth)
        self.assertGreater(iv[0]["F975"], truth)
        self.assertAlmostEqual(iv[0]["F50"], truth, delta=0.01)

    def test_resolved_cold_component_positive_control(self):
        x, borders, _, _ = pairs.normal_grid()
        q = np.sqrt(-2 * np.log((np.arange(40) + 0.5) / 40))
        data = np.r_[q * 0.5, q * 15.0]
        ll = np.exp(-0.5 * ((x[None, :] - data[:, None]) / 0.2) ** 2)
        scores = {}
        for name in ["Gaussian", "Cold"]:
            model = Model(name, np.geomspace(0.1, 60, 81), (1.25,))
            _, info, loo = model.evaluate(model.basis(borders, ll), "flat")
            scores[name] = loo.sum()
        self.assertGreater(scores["Cold"] - scores["Gaussian"], 10)
        self.assertLess(info["cold025"], 0.5)
        self.assertGreater(info["cold975"], 0.5)

    def test_condition_on_selection(self):
        x, b, _, _ = pairs.normal_grid()
        eff = 0.1 + 0.9 * np.exp(-0.5 * (x / 5.0) ** 2)
        model = Model("Cold", np.geomspace(0.1, 60, 41), (1.25,))
        basis, acceptance = model.basis(b, np.ones((3, len(x))), eff)
        _, info, loo = model.evaluate(basis, "flat", acceptance)
        self.assertAlmostEqual(info["kl_nats"], 0)
        np.testing.assert_allclose(loo, 0, atol=1.0e-12)
        # For an informative measurement compare directly with the selected PDF.
        ll = np.exp(-0.5 * ((x - 4.0) / 1.5) ** 2)
        basis, a = model.basis(b, ll[None, :], eff)
        f = model.f[10, 0]
        i, j = model.i[15], model.j[15]
        pdf = np.diff(
            f * pairs.cdf("Rayleigh", b, model.width[i])
            + (1 - f) * pairs.cdf("Rayleigh", b, model.width[j])
        )
        value = model.combine(basis[0]) / model.combine(a)
        self.assertAlmostEqual(
            value.reshape(len(model.f), -1)[10, 15], (pdf * eff) @ ll / (pdf @ eff)
        )
        with self.assertRaises(ValueError):
            model.basis(b, ll[None, :], np.zeros_like(x))

    def test_duplicate_control(self):
        d = primary_pairs()
        self.assertEqual(len(d), 87)
        self.assertEqual(len(select(d, "KHL")), 44)
        for key in ["KHL", "HLK", "LKH"]:
            u = select(d, key).set_index("host")
            self.assertTrue(u.index.is_unique)
            self.assertEqual(u.loc["GJ876", "study"], key[0])

    def test_inputs_are_checked(self):
        verify()
        with TemporaryDirectory() as tmp:
            (Path(tmp) / "population.py").write_text("modified")
            with self.assertRaises(ValueError):
                verify(Path(tmp))


class ReleaseTests(unittest.TestCase):
    def table(self, name):
        return pd.read_csv(HERE / "results" / (name + ".csv"))

    def test_against_original_analysis(self):
        baseline = pd.read_csv(HERE.parent / "model_sensitivity_summary.csv")
        keys = ["sample", "tail", "prior", "model", "n"]
        rerun = self.table("thresholds").query("cut_deg == 1.25")
        joint = rerun.merge(self.table("models"), on=keys, validate="1:1")
        matched = baseline.merge(joint, on=keys, validate="1:1")
        self.assertGreaterEqual(len(matched), 48)
        for field in ["F025", "F50", "F975"]:
            np.testing.assert_allclose(matched[field + "_x"], matched[field + "_y"], atol=0.002)
        np.testing.assert_allclose(matched.dlnZ, matched.dlnZ_Fisher, atol=0.03)

    def test_totals_and_monotonicity(self):
        held = self.table("held_out")
        fits = self.table("models")
        frac = self.table("thresholds")
        keys = ["sample", "tail", "prior"]
        self.assertFalse(held.duplicated(keys + ["host"]).any())
        for name in ["Fisher", "Rayleigh", "Cold", "Mixture"]:
            total = held.groupby(keys)[name + "_v_Gaussian"].sum()
            saved = fits[fits.model == name].set_index(keys).sort_index()
            np.testing.assert_allclose(total, saved.dLOO_Gaussian, atol=1e-7)
        self.assertTrue((frac.F025 <= frac.F50).all() and (frac.F50 <= frac.F975).all())
        for _, g in frac.groupby(keys + ["model"]):
            self.assertEqual(len(g), 5)
            self.assertTrue(np.all(np.diff(g.F50) >= 0))

    def test_disjoint_samples_and_multiplicity(self):
        d = pd.read_csv(ROOT / "constraints.csv").query("source != 'X'")
        self.assertFalse(set(primary_pairs().host) & set(d.host))
        m = self.table("multiplicity").set_index("case").loc["strict"]
        self.assertEqual(m.n_multi, d.transit_multi.sum())
        self.assertEqual(m.n_single + m.n_multi, len(d))
        self.assertTrue(0 < m.p_multi_narrower < 1)

    def test_constant_selection_recovers_reference(self):
        base = self.table("models").query(
            "sample == 'KHL' and tail == 'normal' and prior == 'flat'"
        )
        selected = self.table("selection").query("ratio == 1")
        for col in ["dlnZ_Gaussian", "dLOO_Gaussian"]:
            np.testing.assert_allclose(
                selected.set_index("model").sort_index()[col],
                base.set_index("model").sort_index()[col],
                atol=1e-8,
            )


if __name__ == "__main__":
    unittest.main()
