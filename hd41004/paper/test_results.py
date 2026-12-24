"""Reconstruct the reported quantities from the distributable tables."""
import json
import unittest
from unittest.mock import patch
import numpy as np
from scipy.integrate import quad
from scipy.special import logsumexp
from scipy.stats import norm
import observations as obs
from observations import b, read, OUT, INPUT, RVFILES
from boundaries import encode, decode
from predict import residual_matrix, observed, design, scores
import doppler
import drift
import power
import coupled
import lineage


def load(name):
    return json.loads((OUT / name).read_text())


def main_rows(filename, method="empirical"):
    return [
        r
        for r in read(filename)
        if (r["rv"], r["design"], float(r["rho"]), int(r["days"]), r["method"])
        == ("trend", "standard", 0.0, 4, method)
    ]


class Numerics(unittest.TestCase):
    def test_prior_reweighting(self):
        # Integrate the ratio of the fixed prior to the scale-dependent proposal.
        for width, prec, mu, s in [
            (4.0, 0.016, -8.0, 7.0),
            (3.0, 0.014, 3.0, 19.0),
            (6.0, 0.01, 2.0, 10.0),
        ]:
            logz, mean, var = drift.slope_update(width, prec, np.array([mu]), np.array([s]))

            def integrand(t, k):
                x = mu + t * np.sqrt(prec) * s
                return x ** k * np.exp(
                    norm.logpdf(t)
                    + norm.logpdf(x, scale=width)
                    - norm.logpdf(x, scale=width * s / 10)
                )

            z, m, v = [quad(integrand, -13, 13, args=(k,), epsabs=1.0e-11)[0] for k in range(3)]
            np.testing.assert_allclose(
                [logz[0], mean[0], var[0]], [np.log(z), m / z, v / z - (m / z) ** 2], atol=1.0e-9
            )

    def test_prior_endpoints(self):
        # Remove the need for real data by substituting a synthetic velocity series.
        rng = np.random.default_rng(762)
        t = np.sort(rng.uniform(2451900, 2453000, 58))
        vel = 200.0 + 33 * np.sin((t - b.REF_A) / 145.0) + rng.normal(0, 9, len(t))

        def sample(tag):
            x = np.ones((len(t), 1))
            if tag == "trend":
                x = np.c_[x, (t - b.REF_A) / b.YEAR]
            return t, vel - vel.mean(), x, vel.mean()

        with patch.object(drift, "dataset", side_effect=sample):
            for period in doppler.PERIODS:
                widths = drift.integrate_widths(period, 31, 10, (0.0, np.inf))
                for tag, item in zip(("constant", "trend"), widths):
                    _, w, z = doppler.integrate(*sample(tag)[:3], period, 31, 10)
                    self.assertAlmostEqual(z, item["relative_normalizer"], places=9)
                    self.assertAlmostEqual(1 / (w @ w), item["ess"], places=7)

    def test_classification_likelihood(self):
        rng = np.random.default_rng(145)
        d = observed()
        x = design(d)
        q = np.linalg.qr(x, mode="complete")[0][:, x.shape[1] :]
        np.testing.assert_allclose(q @ q.T, residual_matrix(x, np.eye(len(x))), atol=1.0e-11)
        y = rng.normal(0, 0.2, (5, len(x))) + d["empirical"]
        s = rng.normal(0, 0.13, (128, len(x)))
        l, e, _ = scores(x, np.eye(len(x)), d["group"], y.T, s)
        m, h = power.compare(y @ q, s @ q)
        np.testing.assert_allclose(m, l, atol=1.0e-10)
        np.testing.assert_allclose(h, e, atol=1.0e-9)

    def test_wide_orbit_roundtrip(self):
        class Units:
            total = 1.10
            plx = 25.17

        for r in read("boundary.tsv") + read("coupled.tsv"):
            x = b.unpack(r)
            np.testing.assert_allclose(decode(encode(x, Units), Units), x, atol=1.0e-11)
            self.assertAlmostEqual(
                sum(float(r[k]) for k in ("rv_A", "rv_B", "SOAR", "offset_penalty"))
                + (0.0 if r["method"] == "outside" else float(r["AL"])),
                float(r["score"]),
                places=6,
            )

    @unittest.skipUnless(
        (INPUT / RVFILES[1]).exists() and (INPUT / "soar_all.tar.gz").exists(),
        "requires CORALIE and SOAR",
    )
    def test_orbit_terms(self):
        m = coupled.Coupled(soar="normal", gamma_width=500.0)
        for r in read("boundary.tsv")[:2]:
            x = b.unpack(r)
            a, bv, sky, ast, link = m.terms(x)
            np.testing.assert_allclose(np.r_[a, bv, sky, link], b.Joint.residual(m, x), atol=1e-7)
            np.testing.assert_allclose(ast @ m.X, 0.0, atol=2.0e-7)
            self.assertEqual(ast.size, 42)

    @unittest.skipUnless(
        (INPUT / "UID_0028393_RVC_001.tbl").exists(), "requires older CORALIE releases"
    )
    def test_lineage(self):
        s, a, v, i, t = lineage.match_releases()
        self.assertEqual((len(s), len(a), len(v), len(set(i))), (86, 149, 149, 86))
        self.assertEqual(sum(t < 1), 51)
        self.assertLess(t.max(), 421)
        rows = read("row_matches.tsv")
        np.testing.assert_allclose(
            [float(r["v_blend_minus_A_mps"]) for r in rows], s[:, 1] - a[i, 1], atol=1.0e-7
        )


class Results(unittest.TestCase):
    def test_input_accounting(self):
        manifest = read("raw_sha256.tsv")
        self.assertEqual(set(r["file"] for r in manifest), set(obs.FILES))
        self.assertEqual(
            sum(
                not r["file"].startswith(("field_", "pair_", "north_", "spurious_signal.csv"))
                for r in manifest
            ),
            30,
        )
        self.assertIn("spurious_signal.csv", obs.FILES)
        for prefix, files in (("", 11), ("north_", 13)):
            self.assertEqual(
                sum(r["file"].startswith((prefix + "field_", prefix + "pair_")) for r in manifest),
                files,
            )
        self.assertTrue(all(len(r["sha256"]) == 64 and int(r["bytes"]) > 0 for r in manifest))
        self.assertEqual(
            load("target_selection.json")["counts"], dict(obs.gw.PILOT, astrometry_rows=86)
        )
        s = read("control_counts.tsv")
        self.assertEqual((len(s), len(set(r["source_id"] for r in s))), (24, 24))
        for role, n, w in (("train", 16, 10037), ("holdout", 8, 5298)):
            subset = [r for r in s if r["role"] == role]
            self.assertEqual((len(subset), sum(int(r["windows"]) for r in subset)), (n, w))

    def test_visibility_and_overlap(self):
        r = read("row_matches.tsv")
        x = np.array([float(v["B_minus_mean_kms"]) for v in r])
        y = np.array([float(v["v_blend_minus_A_mps"]) for v in r])
        self.assertAlmostEqual(np.corrcoef(x, y)[0, 1], 0.95041317, places=7)
        self.assertEqual(sum(int(v["in_plot"]) for v in r), 85)
        self.assertLess(
            max(float(v["closest_sec"]) for v in r), min(float(v["next_sec"]) for v in r)
        )
        a, c, j = load("figure_audit.json")["plotted_markers"]
        self.assertEqual(a["red_centres"] + c["red_centres"], j["n_centres"])
        self.assertEqual(j["red_centres"], 233)
        self.assertGreater(j["covered_16px"], 0.999)
        self.assertLess(a["covered_16px"], 0.68)
        for r in read("replacement.tsv"):
            self.assertEqual(int(r["n"]), 148)
            self.assertLess(abs(float(r["lnZ_minus_821"])), 0.42)

    def test_versions_and_environment(self):
        j = load("published_audit.json")
        self.assertEqual((j["n_centres"], j["red_centres"]), (233, 233))
        g = load("environment.json")
        self.assertEqual(g["A_non_single_star"], 0)
        self.assertTrue(g["B_unreliable_astrometry"] and g["B_unreliable_G"])
        self.assertAlmostEqual(g["implied_light_ratio_G"], 10 ** (-0.4 * (g["G_B"] - g["G_A"])))
        from reduce import geometry

        track = np.array(geometry(np.array([0.0, 1.0]), "catalogue"))
        np.testing.assert_allclose(
            track[:, 0], g["separation_east_north_mas"], atol=0.00051, rtol=0
        )
        np.testing.assert_allclose(
            track[:, 1] - track[:, 0], g["pm_difference_masyr"], atol=0.00051, rtol=0
        )

    def test_template_resolution(self):
        r = read("classification_convergence.tsv")
        self.assertEqual(len(r), 4)
        for noise, count in [("gaussian", 2615), ("group_sign", 2721)]:
            x = [t for t in r if t["noise"] == noise]
            self.assertEqual(sum(int(t["larger_correct"]) for t in x), count)
            self.assertTrue(all(int(t["large"]) == 4 * int(t["small"]) for t in x))
            self.assertLess(sum(int(t["flip"]) for t in x), 0.021 * 4096)

    def test_prediction_table(self):
        rows = main_rows("group_scores.tsv")
        d = observed()
        for r in main_rows("scores.tsv"):
            part = [i for i in rows if i["P"] == r["P"]]
            n = np.array([int(s["n"]) for s in part])
            self.assertEqual((len(n), n.sum()), (27, 42))
            self.assertAlmostEqual(
                sum(float(i["log_score"]) for i in part), float(r["sum_log_score"]), places=8
            )
            for key, field in (("null", "ref_sse"), ("prediction", "pred_sse")):
                a = np.array([float(s[field]) for s in part])
                self.assertAlmostEqual(np.sqrt(a.sum() / 42), float(r[key + "_rms"]), places=8)
                self.assertAlmostEqual(
                    np.sqrt(np.mean(a / n)), float(r[key + "_equal_group_rms"]), places=8
                )
            block = [float(i["lnR"]) for i in main_rows("score_checks.tsv") if i["P"] == r["P"]]
            self.assertAlmostEqual(logsumexp(block) - np.log(2.0), float(r["lnR"]), places=8)
        # Rebuild withheld residuals by direct refits, without the Schur routine.
        X = design(d)
        for method, expected in (("gaia", 0.6856), ("empirical", 0.2921), ("pilot", 0.6219)):
            sq = []
            for rec in main_rows("group_scores.tsv", method):
                if rec["P"] != "821":
                    continue
                use = d["group"] != int(rec["group"])
                fit = np.linalg.lstsq(X[use], d[method][use], rcond=None)[0]
                error = d[method][~use] - X[~use] @ fit
                self.assertAlmostEqual(float(rec["ref_sse"]), error @ error, places=9)
                sq.append(error @ error)
            self.assertAlmostEqual(np.sqrt(sum(sq) / 42), expected, delta=0.00015)

    def test_gains_and_counts(self):
        for star, expected, n in [("A", 0.96790, 48), ("B", 0.03096, 24)]:
            sample = [
                float(r["gain"])
                for r in read("paired_shifts.tsv")
                if r["anchor"] == "proxy" and r["star"] == star
            ]
            self.assertEqual(len(sample), n)
            self.assertAlmostEqual(np.median(sample), expected, delta=0.00006)
        for name, tot in (("gaussian", 2603), ("group_sign", 2720)):
            s = [
                r
                for r in read("classification.tsv")
                if r["noise"] == name and r["response"] == "proxy" and r["recovery"] == "pooled"
            ]
            self.assertEqual({int(r["truth"]) for r in s}, {821, 963})
            self.assertEqual(sum(int(r["n"]) for r in s), 4096)
            self.assertEqual(sum(int(r["correct"]) for r in s), tot)
            bins = [
                r
                for r in read("classification_bins.tsv")
                if r["noise"] == name and r["response"] == "proxy"
            ]
            self.assertEqual(sum(int(r["correct"]) for r in bins), tot)

    def test_extra_visits(self):
        extra = read("extrapolation.tsv")
        self.assertEqual((len(extra), sum(int(r["windows"]) for r in extra)), (32, 283))
        self.assertTrue(set(r["transit_id"] for r in extra).isdisjoint(observed()["transit_id"]))
        self.assertEqual(sum(r["multipeak"] == "true" for r in extra), 22)
        self.assertEqual(
            set(r["transit_id"] for r in extra),
            set(r["transit_id"] for r in read("unused_ratios.tsv")),
        )
        for method, goal in (("gaia", 3.653), ("empirical", 1.184)):
            e = np.array([float(r[method + "_err"]) for r in extra])
            self.assertAlmostEqual(np.sqrt(np.mean(e ** 2)), goal, places=3)

    def test_calibration(self):
        s = read("calibration.tsv")
        omitted = set(r["omitted"] for r in s) - {"none"}
        self.assertEqual(
            omitted, {r["source_id"] for r in read("control_counts.tsv") if r["role"] == "train"}
        )
        self.assertEqual(sum(int(r["frequency"]) for r in s if r["omitted"] == "none"), 10000)
        for sid in omitted:
            self.assertEqual(
                {float(r["q"]) for r in s if r["omitted"] == sid}, {0.05, 0.05625, 0.06125, 0.07}
            )
        for q, sign in ((0.05, 1), (0.07, -1)):
            v = next(r for r in s if r["omitted"] == "none" and float(r["q"]) == q)
            self.assertGreater(float(v["score_821_963"]) * sign, 0)

    def test_benchmarks_and_forecast(self):
        rows = read("matched_stars.tsv")
        self.assertEqual(len(rows), 64)
        self.assertTrue(all((int(r["transits"]), int(r["groups"])) == (42, 27) for r in rows))
        self.assertTrue(
            all(float(r["literature"]) < min(float(r["base"]), float(r["shifted"])) for r in rows)
        )
        for plan, goal in [("compact6", 0.67554), ("annual6", 0.83472), ("season12", 0.9502)]:
            tests = [
                r
                for r in read("future_rv.tsv")
                if r["plan"] == plan
                and r["phase"] == "coherent"
                and int(r["degree"]) == 1
                and float(r["noise_mps"]) == 10.0
            ]
            self.assertEqual(len(tests), 2)
            for r in tests:
                self.assertNotEqual(r["train_seed"], r["test_seed"])
            self.assertAlmostEqual(np.mean([float(r["balanced"]) for r in tests]), goal, places=4)


if __name__ == "__main__":
    unittest.main()
