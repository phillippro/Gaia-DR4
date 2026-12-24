"""Offline tests. Input-specific checks run when HD41004_DATA is present."""
import csv
import json
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.integrate import solve_ivp

import binary as b
import forecast as f

DATA = Path(os.getenv("HD41004_DATA", b.DEFAULT))
OUT = Path(os.getenv("HD41004_OUT", Path(__file__).parent / "results"))


class PhysicsTests(unittest.TestCase):
    def test_kepler(self):
        m = np.linspace(-8 * np.pi, 8 * np.pi, 2001)
        for e in (0.0, 0.74, 0.95, 0.999):
            E = b.kepler(m, e)
            np.testing.assert_allclose(E - e * np.sin(E), (m + np.pi) % b.TAU - np.pi, atol=1e-12)

    def test_outer_against_cartesian_integrator(self):
        for z, speed in [(30.0, 0.55), (-55.0, -0.55), (72.0, -1.0)]:
            x = b.initial(z, speed, 963.0, 0.0)
            r, v = b.state(x, 1.1, 25.17)[:2]

            def deriv(t, y):
                return np.r_[y[3:], -b.TAU ** 2 * 1.1 * y[:3] / np.linalg.norm(y[:3]) ** 3]

            for duration in (-26.0, 5.0):
                check = solve_ivp(deriv, (0, duration), np.r_[r, v], rtol=1e-11, atol=1e-13)
                self.assertTrue(check.success)
                xy, rv = b.outer(np.array([b.EPOCH + duration * b.YEAR]), x, 1.1, 25.17)
                np.testing.assert_allclose(xy[:, 0], check.y[:2, -1], atol=1e-8, rtol=0.0)
                self.assertAlmostEqual(rv[0], check.y[5, -1] * b.SPEED, delta=1e-5)

    def test_positive_receding_rv(self):
        a = b.initial(30.0, 0.55, 963.0, 0.0)[6:]
        t = b.REF_A + np.arange(0, 950, 40)

        def depth(jd):
            v = b.inner(jd, a, b.REF_A)[1]
            return b.reflex_axis(a) * np.sqrt(1 - a[5] ** 2) * v

        difference = (depth(t + 0.001) - depth(t - 0.001)) * b.AU / (0.002 * 86400)
        np.testing.assert_allclose(difference, b.inner(t, a, b.REF_A)[2], atol=1e-4)

    def test_translation_and_dark_companion(self):
        pos = np.array([[8.3, 8.7], [5.4, 5.2]])
        sep = np.array([[1.7, -0.5], [0.63, 1.25]])
        shift = np.array([[0.003, -0.002], [-0.001, 0.001]])
        for q in (0.0, 0.05625):
            image = f.psf(pos + shift)[0] + q * f.psf(pos + sep + shift)[0]
            fitted = f.fit_window(image, pos, sep, q)
            np.testing.assert_allclose(fitted - pos, shift, atol=1e-10, rtol=0)
        np.testing.assert_allclose(f.fit_window(f.psf(pos)[0], pos, sep + shift, 0.0), pos)

    def test_amplitude_and_phase_recovery(self):
        rng = np.random.default_rng(12)
        t, h = np.linspace(b.EPOCH - 800, b.EPOCH + 800, 50), rng.uniform(-np.pi, np.pi, 50)
        phase = 0.99971
        temp = f.orbit(t, h, [phase])[0, 0]
        bank = f.orbit(t, h, f.GRID)[0]
        r = f.measure(f.AMPLITUDE * temp, phase, temp, bank, np.eye(50), np.eye(50), t, h)
        self.assertAlmostEqual(r["gain"], 1.0, places=9)
        self.assertLess(abs(r["phase_bias_cycles"]), 1e-7)
        self.assertAlmostEqual(r["null95_mas"], 1.64485362695 * f.NOISE / np.linalg.norm(temp))

    def test_data_guard(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "bkp").mkdir()
            first, second, rel = [root / name for name in b.FILES]
            first.write_text("BJD RV eRV\n2452222 42500 10\n2452223 42511 10\n")
            rel.write_text("BJD sep esep pa epa\n2451234 510 1 170 .3\n")
            second.write_text("BJD RVA RVB\n2452222 42.5 41.1\n")
            self.assertEqual(b.load(root)[1][1][0], 41100.0)
            for value in ("2452222 42.49 41.1", "2455500 42.5 41.1"):
                second.write_text(f"BJD RVA RVB\n{value}\n")
                with self.assertRaises(ValueError):
                    b.load(root)


class ArchiveTests(unittest.TestCase):
    def test_paired_outputs(self):
        with (OUT / "injections.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        keys = {(r["psf"], r["q"], r["injected"], r["phase"]) for r in rows}
        self.assertEqual(len(keys), 144)
        self.assertEqual(len(rows), len(keys))
        for r in rows:
            self.assertEqual(bool(r["null95_mas"]), r["injected"] == "A")
            self.assertLess(abs(float(r["phase_bias_cycles"])), 0.5)
        with (OUT / "forecast.tsv").open() as stream:
            summary = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(summary), 6)
        for row in summary:
            a = float(row["median_A_gain"])
            leakage = float(row["median_B_to_A_gain"])
            self.assertAlmostEqual(a + leakage, 1.0, delta=0.001)
            self.assertGreater(float(row["grouped95_median_mas"]), float(row["white95_median_mas"]))

    def test_all_sensitivity_runs(self):
        with (OUT / "sensitivity.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        for test in ("e80", "floor1p5", "mass085", "link500"):
            for mode in ("fixed", "free"):
                group = [r for r in rows if r["test"] == test and r["mode"] == mode]
                self.assertTrue(group)
                self.assertEqual(group[0]["converged"], "True")
                self.assertAlmostEqual(
                    float(group[0]["chi2"]), min(float(r["chi2"]) for r in group)
                )
                if mode == "fixed":
                    self.assertEqual(float(group[0]["P_A_d"]), 963.0)

    @unittest.skipUnless((DATA / b.FILES[0]).exists(), "Local snapshot absent")
    def test_input_hashes_and_saved_fits(self):
        observed = json.loads((OUT / "fit.json").read_text())
        simulated = json.loads((OUT / "forecast.json").read_text())
        self.assertEqual(observed["input_sha256"], b.provenance([DATA / name for name in b.FILES]))
        self.assertEqual(
            simulated["input_sha256"], b.provenance([DATA / "HD41004_gost.csv", OUT / "fixed.tsv"])
        )
        model = b.Joint(b.load(DATA))
        self.assertEqual((model.na, model.nb, model.rel.shape[1]), (149, 103, 9))
        for label in ["fixed", "free"]:
            r = model.residual(b.unpack(observed[label]))
            self.assertAlmostEqual(r @ r, observed[label]["chi2"], places=6)
        _, cadence = f.visits(DATA / "HD41004_gost.csv")
        self.assertEqual(len(cadence[0]), 75)
        Q = f.orbit_projection(model, b.unpack(b.forecast_branch(OUT)), *cadence)
        np.testing.assert_allclose(Q @ np.sin(cadence[1]), 0.0, atol=1e-10)
        self.assertGreater(np.linalg.eigvalsh(Q).min(), -1e-10)


if __name__ == "__main__":
    unittest.main()
