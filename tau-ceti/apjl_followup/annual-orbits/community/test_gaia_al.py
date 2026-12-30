"""Run with python3 -B community/test_gaia_al.py. No network or parent data needed."""
from dataclasses import replace
import unittest
import numpy as np
from gaia_al import (
    Visits,
    YEAR,
    decode_mixture,
    load_visits,
    orbital_terms,
    projected_track,
    six_models,
    overlap,
    search,
    residual,
    marginal_fit,
    coefficient_prior,
    rows,
)
from pathlib import Path

RESULT = Path(__file__).resolve().parents[1] / "uniform/results"


def fixture(seed=314159):
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(-910, 910, 83))
    ang = rng.uniform(0.0, 2 * np.pi, len(t))
    e, n = np.sin(ang), np.cos(ang)
    X = np.column_stack([e, n, e * t / YEAR, n * t / YEAR, np.sin(2 * np.pi * t / YEAR + ang)])
    h = rng.choice([0.0, 0.33, 0.78, 1.0], len(t))
    V = np.column_stack([1 - h, h])
    sig = rng.uniform(35.0, 130.0, len(t))
    return Visits(
        "12345",
        t,
        X,
        rng.normal(size=len(t)) * sig,
        V,
        (4, 7),
        np.arange(len(t)) // 3,
        sig,
        True,
    )


class GeometryTests(unittest.TestCase):
    def setUp(self):
        self.D = fixture()

    def test_sky_projection_and_sign(self):
        D = self.D
        for a in [1.0, -1.0]:
            v = D.X @ np.arange(5) + a
            r = overlap(D.X, v)
            self.assertAlmostEqual(r["C"], -a)
            self.assertAlmostEqual(r["equivalent_signed_offset"], a)
            self.assertAlmostEqual(r["common_power_loss"], 1.0)
        d = -residual(D.X, np.ones(len(D.t)))
        d /= np.linalg.norm(d)
        per = residual(np.column_stack([D.X, d]), D.y)
        per /= np.linalg.norm(per)
        self.assertAlmostEqual(overlap(D.X, per)["C"], 0.0)
        y = 0.8 * d - 0.6 * per
        u = overlap(D.X, y)
        for k, v in [("C", 0.8), ("common_power_loss", 0.64), ("remaining_rms_fraction", 0.6)]:
            self.assertAlmostEqual(u[k], v, places=12)
        with self.assertRaises(ValueError):
            overlap(D.X, D.X[:, 2])

    def test_weighted_projection_matches_direct_fit(self):
        D = self.D
        f = orbital_terms(D, 354.12, 0.52, 16)
        v = projected_track(f, 0.35, -0.6, 1.6, 280.0)
        z = six_models(D, v)
        norm = lambda A: np.linalg.norm(residual(A / D.sigma[:, None], v / D.sigma)) ** 2
        core = norm(D.X)
        self.assertAlmostEqual(
            1.0 - norm(np.c_[D.X, np.ones(len(v))]) / core, z["overlap"]["common_power_loss"]
        )
        self.assertAlmostEqual(
            1.0 - norm(np.c_[D.X, D.shares]) / core, z["overlap"]["gate_power_loss"]
        )

    def test_eccentric_periastron_and_circle(self):
        D = self.D
        f = orbital_terms(D, 367.21, 0.992, D.t[0])
        np.testing.assert_allclose(f[0], np.r_[D.X[0, :2] * 0.008, 0.0, 0.0], atol=3e-12)
        np.testing.assert_allclose(
            orbital_terms(D, 360),
            np.column_stack(
                [
                    D.X[:, :2] * v[:, None]
                    for v in [np.cos(2 * np.pi * D.t / 360.0), np.sin(2 * np.pi * D.t / 360.0)]
                ]
            ),
            atol=2.0e-14,
        )
        with self.assertRaises(ValueError):
            orbital_terms(D, 443, 1.0)
        with self.assertRaises(ValueError):
            orbital_terms(D, 0.0, 0.1)

    def test_six_fit_coefficients_and_reparameterization(self):
        D = self.D
        Q = orbital_terms(D, 232.0, 0.32, -5)
        b = np.array([84.0, 15.0, -34.0, 76.0])
        y = D.X @ np.arange(5.0) + D.shares @ np.array([-5.0, 15.0]) + Q @ b
        fit = six_models(replace(D, y=y), Q)
        self.assertLess(fit["models"]["M5"]["rss"], 1e-20)
        np.testing.assert_allclose(fit["models"]["M5"]["orbit_coefficients"], b, atol=1e-11)
        r = fit["gate_reference"]
        zero = -5.0 if r == 4 else 15.0
        np.testing.assert_allclose(
            fit["models"]["M5"]["zero_terms_uas"], [zero, 20.0 if r == 4 else -20.0]
        )
        z = six_models(replace(D, y=y, gates=(7, 4), shares=D.shares[:, ::-1]), Q)
        for m in fit["models"]:
            self.assertAlmostEqual(fit["models"][m]["rss"], z["models"][m]["rss"])
        self.assertEqual(fit["models"]["M5"]["rank_gain"], 4)

    def test_rank_and_no_switch(self):
        D = self.D
        E = replace(D, shares=np.ones((len(D.t), 1)), gates=(4,))
        fit = six_models(E, orbital_terms(D, 365.25))
        self.assertEqual(fit["models"]["M2"]["equivalent_to"], "M1")
        self.assertAlmostEqual(fit["models"]["M4"]["rss"], fit["models"]["M5"]["rss"])
        f = six_models(D, np.ones(len(D.t)))
        self.assertFalse(f["models"]["M4"]["identifiable"])
        self.assertIsNone(f["models"]["M4"]["orbit_coefficients"])
        E = replace(D, shares=np.ones_like(D.shares) * 0.5)
        self.assertFalse(six_models(E, orbital_terms(E, 288.0))["models"]["M5"]["identifiable"])

    def test_marginalization_equals_augmented_weighted_fit(self):
        D = self.D
        f = orbital_terms(D, 385.2, 0.4, 205)
        m = np.array([-150.0, 43.0])
        V = np.array([[2700.0, 400.0], [400.0, 4300.0]])
        K = np.diag(D.sigma ** 2) + 150.0 * (D.group[:, None] == D.group)
        result = marginal_fit(D, f, m, V, K)
        W = np.linalg.inv(np.linalg.cholesky(K))
        L = np.linalg.inv(np.linalg.cholesky(V))
        for T, name in [(D.X, "null"), (np.column_stack([D.X, f]), "orbit")]:
            B = np.block([[W @ T, W @ D.shares], [np.zeros((2, T.shape[1])), L]])
            rhs = np.r_[W @ D.y, L @ m]
            z = np.linalg.lstsq(B, rhs, rcond=None)[0]
            self.assertAlmostEqual(
                (B @ z - rhs) @ (B @ z - rhs), result[name]["rss"], places=10
            )
        np.testing.assert_allclose(z[5:9], result["orbit_coefficients"], atol=1.0e-10)
        cov = np.linalg.inv(B.T @ B)
        np.testing.assert_allclose(cov[5:9, 5:9], result["orbit_covariance"], rtol=1.0e-10)
        self.assertTrue(np.allclose(D.y - D.shares @ m, result["mean_adjusted_uas"]))
        with self.assertRaises(ValueError):
            marginal_fit(D, f, m, -V)
        with self.assertRaises(ValueError):
            marginal_fit(replace(D, errors_given=False), f, m, V)

    def test_prior_no_leakage(self):
        D = self.D
        args = dict(
            source_id=D.sid,
            gates=list(D.gates),
            mean_uas=[0, 0],
            predictive_cov_uas2=np.eye(2),
            training_ids=["3243"],
            validated_for_target=True,
        )
        F = orbital_terms(D, 23)
        coefficient_prior(D, F, args)
        for edit in [
            dict(training_ids=[D.sid]),
            dict(source_id="0"),
            dict(training_ids=[]),
            dict(training_ids=D.sid),
            dict(training_ids=[int(D.sid)]),
            dict(training_ids=["a", "a"]),
            dict(gates=[7, 4]),
            dict(validated_for_target=False),
        ]:
            with self.assertRaises(ValueError):
                coefficient_prior(D, F, {**args, **edit})

    def test_published_track_and_scale_response(self):
        from published import diagnose, published_track
        from gaia_al import block_covariance

        D = self.D
        r = dict(
            source_id=D.sid,
            period=329.4,
            eccentricity=0.161,
            t_periastron=-25.0,
            a_thiele_innes=0.25,
            b_thiele_innes=-0.10,
            f_thiele_innes=0.07,
            g_thiele_innes=-0.23,
            G=2.8,
        )
        o = published_track(D, r)
        expected = orbital_terms(D, 329.4, 0.161, -25.0) @ np.array(
            [-100.0, 250.0, -230.0, 70.0]
        )
        np.testing.assert_allclose(o, expected)
        with self.assertRaises(ValueError):
            published_track(D, dict(r, source_id="12346"))
        for cov in (None, block_covariance(D, 0.5)):
            z = diagnose(D, r, -88.0, cov)
            t = z["fixed_subtraction_test"]
            self.assertAlmostEqual(t["s_after"] - z["s_original"], t["delta_s"], places=11)
            self.assertEqual(np.sign(z["C_W"]), -np.sign(t["delta_s"]))
            result = diagnose(replace(D, y=D.y + 110.0), r, -88.0, cov)
            self.assertAlmostEqual(z["s_free"], result["s_free"], places=10)
            self.assertAlmostEqual(
                t["delta_s"], result["fixed_subtraction_test"]["delta_s"], places=10
            )

    def test_real_hd_33564_track(self):
        from published import diagnose, row_for
        import json

        if not (RESULT / "hd_visits.tsv").exists():
            self.skipTest("Requires the bundled example visits")
        data = load_visits(rows(RESULT / "hd_visits.tsv"))
        item = row_for(RESULT / "roster.tsv", data.sid)
        truth = json.loads((RESULT / "cases.json").read_text())["hd"]["precision"]
        z = diagnose(data, item, 15.229279852768911)
        np.testing.assert_allclose(
            [z["C_W"], z["s_original"], z["s_free"], z["equivalent_offset_uas"]],
            [truth["C"], truth["scale"], truth["free_scale"], truth["equivalent"]],
            atol=1.0e-9,
        )
        self.assertGreater(z["fixed_subtraction_test"]["delta_s"], 0.0)

    def test_search_and_wide_grid(self):
        D = self.D
        F = orbital_terms(D, 255.0, 0.52, 303.0)
        m = np.array([-150.0, 43.0])
        V = np.array([[2700.0, 400.0], [400.0, 4300.0]])
        scan = next(search(D, [(255.0, 0.52, 303.0)], reference=(m, V, None)))
        r = six_models(D, F)
        for j in range(3):
            self.assertAlmostEqual(
                scan[f"M{j+3}_M{j}_fraction"],
                r["models"]["M" + str(j + 3)]["fraction_fitted"],
                places=12,
            )
        self.assertAlmostEqual(
            scan["external_delta"], marginal_fit(D, F, m, V)["delta_chi2"], places=11
        )
        # This idealized sky has a parallax column inside the exact annual orbit space.
        # The scanner must flag the rank loss instead of reporting four independent terms.
        annual = next(search(D, [(YEAR, 0.0, 0.0)]))
        self.assertEqual(annual["M3_M0_rank_gain"], 3)
        self.assertIsNone(annual["M3_M0_fraction"])
        # Use a perturbed parallax factor for the four-column comparison.
        P = D.X.copy()
        P[:, 4] += 0.01 * np.cos(4 * np.pi * D.t / YEAR)
        D = replace(D, X=P)
        periods = [20, 75, 180, 365.25, 385.2, 410, 1600.0]
        power = []
        for p in periods:
            model = np.column_stack([D.X, orbital_terms(D, p)])
            power.append(
                1
                - np.linalg.norm(residual(model, D.y)) ** 2
                / np.linalg.norm(residual(D.X, D.y)) ** 2
            )
        E = replace(D, sigma=np.ones(len(D.t)))
        trial = list(search(E, [(p, 0.0, 0.0) for p in periods]))
        np.testing.assert_allclose(power, [v["M3_M0_fraction"] for v in trial], atol=2e-12)

    def test_gate_parsing_and_invalid_data(self):
        self.assertEqual(decode_mixture("0"), {0: 1.0})
        self.assertEqual(decode_mixture("4:0.5,7:0.5"), {4: 0.5, 7: 0.5})
        for x in ["20", "15", "1:-0.1,2:1.1", "4:0.3", "2:0.7,2:0.3", "1:nan"]:
            with self.assertRaises(ValueError):
                decode_mixture(x)
        r = list(rows(RESULT / "tau_visits.tsv"))
        with self.assertRaises(ValueError):
            load_visits([*r, r[0]])
        with self.assertRaises(ValueError):
            load_visits([*r[:-1], {**r[-1], "upper_flags": "1"}])
        with self.assertRaises(ValueError):
            load_visits([*r[:-1], {**r[-1], "gate_weights": "4:0.5,7:0.5"}], "median")

    def test_generalized_cosine_correlated_noise_and_rank(self):
        from gaia_al import weighted_cosine

        D = self.D
        v = orbital_terms(D, 399.6, 0.61, 104) @ np.array([80.0, 52.0, 13.0, 130.0])
        K = np.diag(D.sigma ** 2) + 2800.0 * (D.group[:, None] == D.group)
        y = weighted_cosine(D.X, v, covariance=K, contrasts=D.shares[:, 1])
        direct = six_models(D, v, covariance=K)
        for field in ["C", "common_power_loss", "gate_power_loss"]:
            self.assertAlmostEqual(y[field], direct["overlap"][field], places=12)
        self.assertAlmostEqual(
            y["common_power_loss"], 1.0 - y["rss_common"] / y["rss_sky"], places=12
        )
        self.assertAlmostEqual(
            y["gate_power_loss"], 1.0 - y["rss_gates"] / y["rss_sky"], places=12
        )
        W = np.linalg.inv(K)
        M = np.eye(len(v)) - D.X @ np.linalg.solve(D.X.T @ W @ D.X, D.X.T @ W)
        d, u = -M @ np.ones(len(v)), M @ v
        self.assertAlmostEqual(
            y["C"], d @ W @ u / np.sqrt((u @ W @ u) * (d @ W @ d)), places=12
        )
        for kwargs in [
            dict(sigma=D.sigma, covariance=K),
            dict(covariance=-K),
            dict(covariance=K[:-1, :-1]),
            dict(sigma=-D.sigma),
        ]:
            with self.assertRaises(ValueError):
                weighted_cosine(D.X, v, **kwargs)
        z = next(search(D, [(355.0, 0.2, 50)], covariance=K))
        fits = six_models(D, orbital_terms(D, 355.0, 0.2, 50), K)["models"]
        for j in range(3):
            self.assertAlmostEqual(
                z[f"M{j+3}_M{j}_fraction"], fits[f"M{j+3}"]["fraction_fitted"], places=12
            )

    def test_constrained_information(self):
        from gaia_al import constrained_offset, block_covariance, weighted_cosine

        D = load_visits(rows(RESULT / "tau_visits.tsv"))
        v = projected_track(orbital_terms(D, 385.2), *np.deg2rad([48.0, 60.0, 311.0]), axis=590)
        for noise in (dict(sigma=D.sigma), dict(covariance=block_covariance(D, 0.5))):
            S = noise.get("covariance", np.diag(D.sigma ** 2))
            info = weighted_cosine(D.X, v, **noise)
            old = 0.0
            for width in (0.0, 10.0, 100.0, 1.0e3, 1.0e4):
                fit = constrained_offset(D.X, D.y, v, -88.0, width, **noise)
                alt = marginal_fit(D, v, [-88.0], [[width ** 2]], S)
                self.assertAlmostEqual(fit["scale"], alt["orbit_coefficients"][0], places=8)
                self.assertAlmostEqual(
                    fit["conditional_scale_error"] ** 2, alt["orbit_covariance"][0, 0], places=8
                )
                self.assertGreaterEqual(fit["fractional_information_loss"], old)
                old = fit["fractional_information_loss"]
            self.assertAlmostEqual(old, info["common_power_loss"], places=4)
            zero = constrained_offset(D.X, D.y, v, 0.0, 100.0, **noise)
            pred = constrained_offset(D.X, D.y, v, -88.0, 100.0, **noise)
            self.assertEqual(
                zero["fractional_information_loss"], pred["fractional_information_loss"]
            )
            self.assertNotEqual(zero["scale"], pred["scale"])

    def test_invalid_constraint(self):
        from gaia_al import constrained_offset

        D = load_visits(rows(RESULT / "tau_visits.tsv"))
        v = -np.ones_like(D.y)
        for w, mode in [
            (-1.0, dict(sigma=D.sigma)),
            (np.inf, dict(sigma=D.sigma)),
            (10.0, {}),
            (10.0, dict(sigma=D.sigma, covariance=np.eye(len(v)))),
        ]:
            with self.assertRaises(ValueError):
                constrained_offset(D.X, D.y, v, 0.0, w, **mode)

    def test_pearson_counterexample(self):
        from gaia_al import weighted_cosine

        x = np.arange(16.0)[:, None]
        H = np.cos((2.0 * x + 1) * np.arange(1, 6)[None, :] * np.pi / 32)
        y = -np.ones(len(H))
        z = weighted_cosine(H, y)
        self.assertAlmostEqual(z["C"], 1.0)
        self.assertAlmostEqual(z["diagnostic_C2"], 1.0)
        self.assertLess(np.std(residual(H, y)), 1.0e-14)
        self.assertIsNone(z["centered_correlation"])
        self.assertIsNone(z["fixed_scale_se_factor"])

    def test_weighting_and_centering_are_different(self):
        from gaia_al import weighted_cosine, block_covariance

        D = load_visits(rows(RESULT / "tau_visits.tsv"))
        v = projected_track(orbital_terms(D, 385.2), *np.deg2rad([48.0, 60.0, 311.0]), axis=590)
        z = weighted_cosine(D.X, v, sigma=D.sigma)
        self.assertAlmostEqual(z["C"], 0.7592893144, places=8)
        null = weighted_cosine(D.X, v, sigma=D.sigma, contrasts=np.zeros(len(v)))
        self.assertEqual(null["gate_rank"], 1)
        duplicate = weighted_cosine(D.X, v, sigma=D.sigma, contrasts=np.ones(len(v)))
        self.assertEqual(duplicate["gate_rank"], 1)
        with self.assertRaises(ValueError):
            weighted_cosine(D.X, v, contrasts=np.full(len(v), np.nan))
        self.assertAlmostEqual(z["fixed_scale_se_factor"], 1.5366808623, places=8)
        self.assertAlmostEqual(z["centered_correlation"], 0.44494666635, places=8)
        self.assertAlmostEqual(z["gate_extra_power_loss"], 0.0, places=12)
        chi = weighted_cosine(D.X, v, covariance=block_covariance(D, 0.5))
        self.assertEqual(round(chi["common_power_loss"] * 100, 1), 55.4)
        for x in [-0.1, 1.0, np.nan]:
            with self.assertRaises(ValueError):
                block_covariance(D, x)
        with self.assertRaises(ValueError):
            block_covariance(replace(D, errors_given=False), 0.5)
        self.assertAlmostEqual(
            weighted_cosine(D.X, v, sigma=D.sigma * 10)["C"], z["C"], places=12
        )
        b = six_models(D, v, block_covariance(D, 0.5))
        self.assertAlmostEqual(
            b["overlap"]["diagnostic_C2"], chi["common_power_loss"], places=12
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
