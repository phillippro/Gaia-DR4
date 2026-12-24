"""Reproduce the Gaia fit panels and the blend experiment from released tables."""
import json
import unittest
import numpy as np
from observations import OUT, read, b, TARGET
from predict import observed, design, PERIODS, groups
from gaia_fit import physical_fit, physical_rows, fit_scans, rms
from scan_bias import designs, residuals, split
from blend_trials import integrate, SIZES
from pair_transfer import compare


def columns(rows, omit=("transit_id", "primary_id")):
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k not in omit}


class TransitPlot(unittest.TestCase):
    def test_full_and_held(self):
        d = observed()
        X = design(d)
        rows = read("gaia_fit.tsv")
        s = json.loads((OUT / "gaia_fit_summary.json").read_text())
        self.assertEqual(s["source_id"], TARGET)
        np.testing.assert_array_equal([r["transit_id"] for r in rows], d["transit_id"])
        z = columns(rows)
        np.testing.assert_allclose(z["corrected"], d["empirical"], rtol=0, atol=1.0e-11)
        np.testing.assert_allclose(z["released"] + z["correction"], z["corrected"], atol=1.0e-11)
        np.testing.assert_allclose(
            z["year_tcb"], 2000 + (d["bjd_tcb"] - 2451545) / b.YEAR, atol=1e-10
        )
        for per in PERIODS:
            stats = s[str(per)]
            ref = z[f"fitted_{per}"] - z[f"offset_{per}"]
            np.testing.assert_allclose(ref, z["reference_fit"], rtol=0, atol=1e-10)
            np.testing.assert_allclose(
                z[f"fitted_{per}"], X @ stats["beta"] + z[f"sky_al_{per}"], rtol=0, atol=1.0e-10
            )
            oc = z[f"oc_{per}"]
            np.testing.assert_allclose(z["corrected"] - z[f"fitted_{per}"], oc, atol=1.0e-10)
            np.testing.assert_allclose(X.T @ oc, 0, atol=1.0e-9)
            np.testing.assert_allclose(X.T @ z[f"offset_{per}"], 0, atol=1.0e-9)
            self.assertTrue(np.all(z[f"q16_{per}"] <= z[f"q84_{per}"]))
            self.assertAlmostEqual(stats["fitted_rms"], rms(oc), places=10)
            held = z[f"held_oc_{per}"]
            np.testing.assert_allclose(z["corrected"] - z[f"pred_{per}"], held, atol=1.0e-10)
            self.assertTrue(np.all(z[f"pred_sd_{per}"] > 0))
            self.assertAlmostEqual(stats["held_rms"], rms(held), places=10)
            for r in read("influence.tsv"):
                j = d["group"] == int(r["group"])
                self.assertAlmostEqual(np.sum(held[j] ** 2), float(r[f"sse_{per}"]), places=9)
                self.assertAlmostEqual(
                    np.sum(z["reference_held_oc"][j] ** 2), float(r["sse_emp"]), places=9
                )
        self.assertAlmostEqual(rms(z["fitted_821"] - z["fitted_963"]), 0.02279344, places=7)
        self.assertAlmostEqual(s["fit_difference_rms"], 0.02279344, places=7)

    def test_posterior_variance(self):
        # Direct mixture for a small toy problem. One column is deliberately
        # a pure nuisance motion and must not affect the likelihood.
        rng = np.random.default_rng(332)
        X = rng.normal(size=(22, 4))
        y = rng.normal(size=22)
        s = rng.normal(size=(4, 22))
        s[0] = 0
        s[1] = X @ rng.normal(size=4)
        keep = np.arange(22) < 18
        p, _ = fit_scans(X, y, s, keep, ~keep)
        A = X[keep]
        B = X[~keep]
        dof = len(A) - A.shape[1]
        weights = []
        means = []
        variances = []
        for z in s:
            beta = np.linalg.lstsq(A, (y - z)[keep], rcond=None)[0]
            ss = np.sum(((y - z)[keep] - A @ beta) ** 2)
            weights.append(ss ** (-0.5 * dof))
            means.append(z[~keep] + B @ beta)
            variances.append(ss / (dof - 2) * (1 + np.diag(B @ np.linalg.inv(A.T @ A) @ B.T)))
        np.testing.assert_allclose(weights[0], weights[1], rtol=1.0e-11)
        w = np.array(weights) / sum(weights)
        mu = w @ np.array(means)
        var = w @ (np.array(variances) + np.array(means) ** 2) - mu ** 2
        np.testing.assert_allclose(mu, p["fitted"], rtol=1.0e-11)
        np.testing.assert_allclose(var, p["pred_sd"] ** 2, rtol=1.0e-11)
        y[~keep] += 1000.0
        p2, _ = fit_scans(X, y, s, keep, ~keep)
        np.testing.assert_array_equal(p["fitted"], p2["fitted"])
        np.testing.assert_array_equal(p["pred_sd"], p2["pred_sd"])

    def test_sky_constraint(self):
        d = observed()
        rows = read("gaia_joint.tsv")
        np.testing.assert_array_equal([r["transit_id"] for r in rows], d["transit_id"])
        a = columns(rows)
        along = np.array([np.sin(d["h"]), np.cos(d["h"])])
        for per, rec in physical_rows().items():
            expected = physical_fit(d, rec)
            for k, v in expected.items():
                np.testing.assert_allclose(v, a[f"{k}_{per}"], atol=2e-9, rtol=0)
            sky = np.array([a[f"east_{per}"], a[f"north_{per}"]])
            obs = a[f"obs_al_{per}"]
            np.testing.assert_allclose(
                (sky * along).sum(axis=0), a[f"orbit_al_{per}"], atol=1.0e-10
            )
            foot = sky + along * a[f"residual_{per}"]
            np.testing.assert_allclose((foot * along).sum(axis=0), obs, atol=1.0e-10)
            np.testing.assert_allclose(
                obs + a[f"linear_al_{per}"] + a[f"wide_al_{per}"], d["empirical"], atol=1.0e-10
            )
        for r in read("boundary.tsv"):
            if r["case"] == "distance":
                physical_fit(d, r)


class BiasChecks(unittest.TestCase):
    def test_bases_and_group_exclusion(self):
        d = observed()
        g = d["group"]
        tab = read("scan_models.tsv")
        table = {(r["mode"], r["response"], r["basis"]): r for r in tab}
        X = dict(designs(d))
        measured = columns(read("scan_residuals.tsv"))
        y = measured["separation_al_mas"]
        np.testing.assert_allclose(
            X["base"] @ np.linalg.lstsq(X["base"], y, rcond=None)[0], y, rtol=0, atol=1.0e-9
        )
        for mode in ("group", "year", "gap5", "gap10", "gap15"):
            folds = list(split(d, mode))
            np.testing.assert_array_equal(np.sum([te for _, te in folds], axis=0), np.ones(len(g)))
            for tr, te in folds:
                self.assertFalse(set(g[tr]) & set(g[te]))
                if mode.startswith("gap"):
                    dist = abs(np.sin(d["h"][tr, None] - d["h"][te])).min()
                    self.assertGreater(dist, np.sin(np.radians(float(mode[3:]))))
            for which in ("gaia", "empirical"):
                for label, M in X.items():
                    r, _ = residuals(M, d[which], folds)
                    row = table[mode, which, label]
                    self.assertAlmostEqual(rms(r), float(row["held_rms"]), places=6)
                    if mode == "group":
                        np.testing.assert_allclose(
                            r, measured[f"{which}_{label}_held_oc"], atol=1e-7
                        )
        self.assertEqual(len(tab), len(table))
        self.assertAlmostEqual(
            float(table["group", "gaia", "separation5"]["held_rms"]), 0.3798059, places=6
        )
        z = columns(read("scan_deletions.tsv"))
        self.assertTrue(np.all(z["rms_gain"] > 0))
        self.assertEqual(len(z["rms_gain"]), 27)
        r = measured["gaia_separation5_held_oc"]
        s = measured["empirical_harmonic3_held_oc"]
        self.assertEqual(sum(rms(r[g == k]) > rms(s[g == k]) for k in np.unique(g)), 13)

    def test_acceleration_transfer(self):
        d = observed()
        a = columns(read("acceleration_weights.tsv"))
        b0 = columns(read("blend_shifts.tsv"))
        z = {
            row["source"]: row
            for row in read("blend_acceleration.tsv")
            if row["basis"] == "harmonic3"
        }
        g = np.array([104.382, -252.513])
        g = g / np.linalg.norm(g)
        for k in ("measured", "central_analytic", "central_empirical", "central_corrected"):
            shift = d["gaia"] - d["empirical"] if k == "measured" else b0[k]
            coeff = np.linalg.lstsq(design(d), shift, rcond=None)[0]
            pred = 2 * g @ coeff[6:8]
            self.assertAlmostEqual(pred, float(z[k]["bias_acc"]), places=10)
            self.assertAlmostEqual(
                pred, sum(a["measured_contribution" if k == "measured" else k]), places=10
            )
            self.assertAlmostEqual(
                float(z[k]["residual_acc"]) + pred, float(z[k]["release_acc"]), places=10
            )
        self.assertAlmostEqual(float(z["central_analytic"]["bias_acc"]), -0.842558, places=5)

    def test_importance_sampling(self):
        rng = np.random.default_rng(8999)
        Y = rng.normal(size=(90, 12))
        S = rng.normal(size=(200, 12))
        w = rng.uniform(0.1, 1.3, len(S))
        z, e = integrate(Y, S, w)
        signal = np.vstack([S, -S])
        rss = np.sum((Y[:, None, :] - signal[None, :, :]) ** 2, axis=2)
        a = np.tile(w, 2) * (rss / np.sum(Y ** 2, axis=1)[:, None]) ** (-Y.shape[1] / 2)
        np.testing.assert_allclose(z, np.log(a.mean(axis=1)), rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(e, a.sum(axis=1) ** 2 / (a * a).sum(axis=1), rtol=1e-10)

    def test_counterfactual(self):
        trials = read("blend_trials.tsv")
        dist = read("blend_distributions.tsv")
        self.assertEqual({row["basis"] for row in trials}, set(SIZES))
        for r in trials:
            k = r["centroid"]
            if r["noise"] != "gaussian" or k not in {
                "zero",
                "central_analytic",
                "central_empirical",
                "central_corrected",
            }:
                continue
            rows = [x for x in dist if x["basis"] == r["basis"] and x["centroid"] == k]
            z = columns(rows, ("basis", "noise", "centroid"))
            self.assertEqual(len(rows), int(r["n"]))
            np.testing.assert_array_equal(z["trial"], np.arange(len(rows)))
            delta = z["lnR821"] - z["lnR963"]
            np.testing.assert_allclose(delta, z["delta"], atol=1e-11)
            self.assertEqual(int(r["prefer963_10"]), sum(delta < -np.log(10)))
            self.assertEqual(int(r["prefer821_10"]), sum(delta > np.log(10)))
            self.assertEqual(
                int(r["prefer963_vs_both_10"]),
                sum((delta < -np.log(10)) & (z["lnR963"] > np.log(10))),
            )
        primary = next(
            x
            for x in trials
            if x["basis"] == "base"
            and x["noise"] == "gaussian"
            and x["centroid"] == "central_analytic"
        )
        self.assertEqual(int(primary["prefer963_10"]), 863)
        original = {
            (r["basis"], r["method"], int(r["P"])): float(r["lnR"])
            for r in read("blend_orbits.tsv")
        }
        for r in read("blend_data_check.tsv"):
            ref = original[r["basis"], r["method"], 821] - original[r["basis"], r["method"], 963]
            self.assertAlmostEqual(float(r["delta"]), ref, delta=0.06)

    def test_external_pairs(self):
        south = self.check_pairs("", 52, 10)
        north = self.check_pairs("north_", 41, 11)
        self.assertFalse(south & north)

    def check_pairs(self, prefix, candidates, n):
        screen = read(prefix + "pair_screening.tsv")
        self.assertEqual(len({r["primary_id"] for r in screen}), candidates)
        ids = [r["primary_id"] for r in read(prefix + "pair_selection.tsv")]
        self.assertEqual({r["primary_id"] for r in screen if r["reason"] == "selected"}, set(ids))
        self.assertEqual((len(ids), len(set(ids))), (n, n))
        excluded = {r["source_id"] for r in read("control_selection.tsv")} | {TARGET}
        self.assertFalse(excluded & set(ids))
        summaries = {r["primary_id"]: r for r in read(prefix + "pair_transfer.tsv")}
        counts = {r["primary_id"]: r for r in read(prefix + "pair_counts.tsv")}
        self.assertEqual(set(ids), set(counts))
        rows = read(prefix + "pair_transits.tsv")
        for pair in read(prefix + "pair_selection.tsv"):
            i = pair["primary_id"]
            if counts[i]["status"] != "used":
                self.assertNotIn(i, summaries)
                continue
            for k in ("east_mas", "north_mas", "east_rate", "north_rate"):
                pair[k] = float(pair[k])
            d = columns([r for r in rows if r["primary_id"] == i])
            np.testing.assert_array_equal(d["group"], groups(d))
            self.assertEqual(sum(d["n"]), int(counts[i]["windows"]))
            self.assertGreaterEqual(len(d["t"]), 28)
            self.assertGreaterEqual(len(np.unique(d["group"])), 18)
            result = compare(d, pair)
            for k, v in result.items():
                if k != "primary_id":
                    self.assertAlmostEqual(v, float(summaries[i][k]), delta=1e-7)
        return set(ids)

    def test_peak_rule(self):
        from peak_test import summarize

        result = read("peak_results.tsv")
        flags = read("peak_flags.tsv")
        self.assertEqual(len(set((r["primary_id"], r["transit_id"]) for r in flags)), len(flags))
        self.assertEqual(sum(int(r["transits"]) for r in result), len(flags))
        self.assertEqual(
            {r["primary_id"] for r in result},
            {TARGET}
            | {
                r["primary_id"]
                for prefix in ("", "north_")
                for r in read(prefix + "pair_transfer.tsv")
            },
        )
        for s in result:
            i = s["primary_id"]
            visits = [r for r in flags if r["primary_id"] == i]
            path = ("north_" if s["sample"] == "north" else "") + (
                "pair_target_transits.tsv" if i == TARGET else "pair_transits.tsv"
            )
            obs = [r for r in read(path) if r["primary_id"] == i]
            self.assertEqual([r["transit_id"] for r in obs], [r["transit_id"] for r in visits])
            d = columns(obs)
            m = np.array([int(r["multipeak"]) for r in visits], dtype=bool)
            self.assertEqual(m.sum(), int(s["multi"]))
            self.assertEqual(
                s["stratum"], "multiple" if m.all() else "mixed" if m.any() else "single"
            )
            if i == TARGET:
                self.assertFalse(m.any())
                self.assertTrue(all(r["blended"] == "1" for r in visits))
            y = np.where(m, d["gaia"], d["empirical"])
            X = design(d)
            err = np.empty_like(y)
            for k in np.unique(d["group"]):
                j = d["group"] != k
                v = np.linalg.lstsq(X[j], y[j], rcond=None)[0]
                err[~j] = y[~j] - X[~j] @ v
            np.testing.assert_allclose(err, [float(r["held_flag"]) for r in visits], atol=1e-7)
            self.assertAlmostEqual(rms(err), float(s["flag_rule"]), delta=1e-7)
            if m.all() or not m.any():
                self.assertAlmostEqual(
                    float(s["flag_rule"]), float(s["released" if m.all() else "images"]), places=9
                )
        summary = read("peak_summary.tsv")
        self.assertEqual(len(summary), 8)
        for v, r in zip(summarize(result), summary):
            for k, w in v.items():
                if isinstance(w, str):
                    self.assertEqual(w, r[k])
                else:
                    self.assertAlmostEqual(w, float(r[k]), delta=1e-8)

    def test_inclination_cut(self):
        from orientation import CUTS

        sums = read("orientation.tsv")
        self.assertEqual(len(sums), len(CUTS) * len(SIZES) * len(PERIODS) * 2)
        ratios = {(r["basis"], r["method"]): r for r in read("blend_data_check.tsv")}
        for r in sums:
            if not int(r["minimum_angle"]):
                ref = ratios[r["basis"], r["method"]]
                self.assertAlmostEqual(float(ref["lnR" + r["P"]]), float(r["lnR"]), places=9)
            angles = [float(r[k]) for k in ("minimum_angle", "angle16", "angle50", "angle84")]
            self.assertTrue(angles == sorted(angles) and angles[-1] <= 90.0)
            self.assertTrue(
                0 <= float(r["posterior_below10"]) <= float(r["posterior_below20"]) <= 1.0
            )
            if int(r["minimum_angle"]) >= 20:
                self.assertEqual(float(r["posterior_below20"]), 0.0)
            axes = [float(r["alpha" + k]) for k in ("16", "50", "84")]
            self.assertTrue(axes == sorted(axes) and axes[0] > 0)

    def test_moving_primary(self):
        from collections import defaultdict

        cells = defaultdict(list)
        for r in read("blend_signal_scores.tsv"):
            cells[r["basis"], r["centroid"], int(r["truth"])].append(r)
        tab = read("blend_signal.tsv")
        self.assertEqual(len(tab), len(SIZES) * len(PERIODS) * 4)
        self.assertEqual(len(tab), len(cells))
        for r in tab:
            p = int(r["truth"])
            sim = cells[r["basis"], r["centroid"], p]
            z = columns(sim, ("basis", "centroid"))
            np.testing.assert_array_equal(z["trial"], np.arange(1024))
            np.testing.assert_allclose(z["lnR821"] - z["lnR963"], z["delta"], atol=1e-9)
            sign = 1 if p == 821 else -1
            x = z["delta"] * sign
            self.assertEqual(int(r["correct"]), sum(x > 0))
            self.assertEqual(int(r["wrong10"]), sum(x < -np.log(10)))
            self.assertEqual(int(r["correct10"]), sum(x > np.log(10)))
            for part in ("first", "second"):
                self.assertEqual(
                    int(r["wrong10_" + part]), sum(sign * z["delta_" + part] < -np.log(10))
                )
        checks = read("blend_signal_check.tsv")
        self.assertEqual(len(checks), 2 * 3 * 12)
        self.assertTrue(
            all(float(r["max_error"]) >= float(r["rms_linear_error"]) >= 0 for r in checks)
        )

    def test_catalogue_peak(self):
        from angle_test import FREQUENCIES, PROJECTIONS

        d = observed()
        cat = read("scan_catalogue.tsv")
        self.assertEqual(len(cat), 22)
        self.assertEqual(
            {r["primary_id"] for r in cat},
            {TARGET}
            | {
                r["primary_id"]
                for prefix in ("", "north_")
                for r in read(prefix + "pair_selection.tsv")
            },
        )
        self.assertEqual(cat[0]["primary_id"], TARGET)
        self.assertEqual((int(cat[0]["astro_n_obs"]), int(cat[0]["n"])), (56, 42))
        self.assertAlmostEqual(float(cat[0]["period_d"]), 90.59340583, places=7)
        self.assertAlmostEqual(float(cat[0]["astro_scanangle_ampl35"]), 1.8670362)
        summary = read("circular_summary.tsv")
        self.assertEqual(len(summary), 12)
        rows = read("circular_fit.tsv")
        self.assertEqual([r["transit_id"] for r in rows], list(d["transit_id"]))
        table = columns(rows)
        Y = np.c_[d["gaia"], d["empirical"]]
        bias = columns(read("blend_shifts.tsv"))
        Y = np.c_[Y, bias["central_analytic"], bias["central_empirical"]]
        X = design(d)[:, :5]
        fitted = X @ np.linalg.lstsq(X, Y, rcond=None)[0]
        for f in (float(cat[0]["astro_circ_freq"]), 1.0 / 821, 1.0 / 963):
            phase = 2 * np.pi * f * (d["bjd_tcb"] - 2451545.0)
            Z = np.c_[X, X[:, :2] * np.cos(phase[:, None]), X[:, :2] * np.sin(phase[:, None])]
            full = Z @ np.linalg.lstsq(Z, Y, rcond=None)[0]
            for j, label in enumerate(PROJECTIONS):
                r = next(a for a in summary if a["response"] == label and a["basis"] == "five")
                expected = (1 - ((Y - full) ** 2).sum(axis=0) / ((Y - fitted) ** 2).sum(axis=0))[j]
                key = "catalogue_power" if f > 0.01 else "power" + str(round(1 / f))
                self.assertAlmostEqual(expected, float(r[key]), places=10)
                if f > 0.01:
                    np.testing.assert_allclose(
                        (full - fitted)[:, j], table[label + "_signal"], atol=1e-8
                    )
                    np.testing.assert_allclose(
                        (Y - fitted)[:, j], table[label + "_residual"], atol=1e-8
                    )
                    self.assertAlmostEqual(
                        rms(table[label + "_signal"]), float(r["catalogue_fitted_rms"]), places=10
                    )
        all_scans = read("circular_scans.tsv")
        for r in summary:
            scan = [s for s in all_scans if s["basis"] == r["basis"]]
            np.testing.assert_allclose(
                [float(v["frequency"]) for v in scan], FREQUENCIES, atol=1e-10
            )
            q = np.array([float(v[r["response"]]) for v in scan])
            self.assertTrue(np.all((q >= 0) & (q <= 1)))
            self.assertAlmostEqual(1 / FREQUENCIES[np.argmax(q)], float(r["peak_period"]), places=9)
            self.assertAlmostEqual(max(q), float(r["peak_power"]), places=10)
        omitted = read("circular_omission.tsv")
        self.assertEqual(len(omitted), 108)
        self.assertEqual(
            {(s["response"], int(s["group"])) for s in omitted},
            {(k, g) for k in PROJECTIONS for g in range(1, 28)},
        )

    def test_flag_controls(self):
        from flag_controls import matched, operator

        take = np.array([True, True, False, True, False, False])
        bins = np.array_split(np.arange(6), 2)
        exact, full = matched(bins, take, np.random.default_rng(450))
        self.assertTrue(full)
        self.assertEqual(exact.shape, (9, 6))
        self.assertEqual(len(np.unique(exact, axis=0)), 9)
        self.assertTrue(np.any((exact == take).all(axis=1)))
        tab = read("flag_controls.tsv")
        checks = read("flag_omissions.tsv")
        ref = {r["primary_id"]: r for r in read("peak_results.tsv") if r["stratum"] == "mixed"}
        self.assertEqual(set(ref), {r["primary_id"] for r in tab})
        self.assertEqual(len(tab), 13)
        self.assertEqual(len(checks), 512)
        for r in tab:
            j = r["primary_id"]
            g = ref[j]
            self.assertEqual(int(r["k"]), int(g["transits"]) - int(g["multi"]))
            self.assertAlmostEqual(float(r["flag_rule"]), float(g["flag_rule"]), places=8)
            subset = [q for q in checks if q["primary_id"] == j]
            self.assertEqual(len(subset), int(r["groups"]))
            v = [float(q["ratio"]) for q in subset]
            self.assertAlmostEqual(min(v), float(r["omit_min"]), places=8)
            self.assertAlmostEqual(max(v), float(r["omit_max"]), places=8)
            for key in ("any", "quartile"):
                values = [float(r[key + "_p" + s]) for s in ("05", "50", "95")]
                self.assertEqual(values, sorted(values))
                self.assertLessEqual(int(r[key + "_matched"]), int(r[key + "_at_least_as_good"]))
                if r[key + "_exhaustive"] == "1":
                    self.assertEqual(int(r[key + "_matched"]), 1)
        # A second direct fit for every fold of the difficult N03 exclusion.
        rows = [
            r for r in read("north_pair_transits.tsv") if r["primary_id"] == "4593721789435968256"
        ]
        zz = columns(rows)
        x = design(zz)
        keep = zz["group"] != 28
        h = operator(x, zz["group"], keep)
        np.testing.assert_allclose(h @ x, 0, atol=1e-9)
        self.assertTrue(np.all(h[:, ~keep] == 0))
        e = np.zeros(len(rows))
        for k in np.unique(zz["group"][keep]):
            tr = keep & (zz["group"] != k)
            te = keep & ~tr
            e[te] = zz["gaia"][te] - x[te] @ np.linalg.lstsq(x[tr], zz["gaia"][tr], rcond=None)[0]
        np.testing.assert_allclose(e[keep], h @ zz["gaia"], atol=1e-9)
        self.assertAlmostEqual(rms(e[keep]), 0.2605316288, places=8)


class ArticleChecks(unittest.TestCase):
    def test_article_index_and_comparisons(self):
        """Catch drift of the printed comparisons when a data table is rebuilt."""
        import re
        from pathlib import Path

        p = Path(__file__).resolve().parent
        doc = (p / "manuscript.md").read_text()
        figs = re.findall(r"^!\[Fig\. (\d+)\. .*?\]\((figures/[^)]+)\)$", doc, re.M)
        self.assertEqual([int(r[0]) for r in figs], list(range(1, 16)))
        self.assertEqual(
            {r[1] for r in figs}, {str(q.relative_to(p)) for q in (p / "figures").glob("*.png")}
        )
        self.assertEqual(
            [int(k) for k in re.findall(r"^\*Table (\d+)\.", doc, re.M)], list(range(1, 8))
        )
        self.assertEqual(
            [int(k) for k in re.findall(r"^\[(\d+)\] ", doc, re.M)], list(range(1, 20))
        )
        pages = re.split(r"<!-- page \d+ \| [^>]+ -->", doc)
        self.assertIn("(figures/gaia_fit.png)", pages[5])
        self.assertIn("(figures/gaia_joint.png)", pages[16])
        self.assertIsNone(re.search(r"\b[A-Z]{3,}_[A-Z]{3,}\b", doc))
        for r in read("peak_summary.tsv"):
            group = {
                "single": "Never",
                "mixed": "Some visits",
                "multiple": "Every visit",
                "all": "All strata",
            }[r["stratum"]]
            cols = [r["sample"].capitalize(), group, r["n"]] + [
                f'{float(r["median_"+k]):.3f}'
                for k in ("images_over_released", "flag_over_released", "flag_over_images")
            ]
            self.assertIn("| " + " | ".join(cols) + " |", doc)
        all_images = {r["primary_id"]: float(r["images"]) for r in read("peak_results.tsv")}
        for r in read("flag_controls.tsv"):
            shape = r["sample"][0].upper() + r["rank"].zfill(2)
            cols = [shape, r["k"] + " / " + r["n"]]
            cols.extend(
                f"{v:.3f}"
                for v in (
                    float(r["released"]),
                    all_images[r["primary_id"]],
                    float(r["flag_rule"]),
                    float(r["smallest_al"]),
                    float(r["quartile_p50"]),
                )
            )
            cols.append("–".join(f"{float(r[k]):.2f}" for k in ("omit_min", "omit_max")))
            self.assertIn("| " + " | ".join(cols) + " |", doc)

    def test_main_text_extreme_counts(self):
        for truth, centroid, wrong in [
            (821, "ideal", 3),
            (821, "analytic", 769),
            (821, "empirical", 976),
            (963, "analytic", 0),
        ]:
            row = next(
                x
                for x in read("blend_signal.tsv")
                if x["basis"] == "base" and x["centroid"] == centroid and int(x["truth"]) == truth
            )
            self.assertEqual(int(row["wrong10"]), wrong)
        results = [
            r
            for r in read("peak_results.tsv")
            if r["sample"] == "north" and r["stratum"] == "mixed"
        ]
        self.assertEqual(
            (
                len(results),
                sum(float(r["flag_over_images"]) < 1 for r in results),
                sum(float(r["flag_over_released"]) < 1 for r in results),
            ),
            (7, 7, 6),
        )
        omission = read("circular_omission.tsv")
        release = [r for r in omission if r["response"] == "released"]
        self.assertEqual(
            [int(r["group"]) for r in release if abs(float(r["difference_cycles"])) >= 1], [7]
        )


class InterpretationChecks(unittest.TestCase):
    def test_circular_and_scan_terms(self):
        from frequency_control import models

        tab = read("frequency_control.tsv")
        cat = read("scan_catalogue.tsv")
        source_f = float(cat[0]["astro_circ_freq"])
        self.assertEqual(
            sum(abs(float(r["astro_circ_freq"]) - source_f) < 1.0 / 1852 for r in cat[1:]), 14
        )
        self.assertEqual(len(tab), 24)
        root = {(r["basis"], r["method"]): float(r["delta"]) for r in read("blend_data_check.tsv")}
        d = observed()
        for name, x in models(d):
            r = next(a for a in tab if a["response"] == "released" and a["basis"] == name)
            self.assertEqual(int(r["columns"]), x.shape[1])
            held, _ = residuals(x, d["gaia"], split(d, "group"))
            self.assertAlmostEqual(float(r["reference_held_rms"]), rms(held), places=9)
            val = float(r["lnR821"]) - float(r["lnR963"])
            self.assertAlmostEqual(val, float(r["delta"]), places=9)
            if name in ("base", "harmonic3"):
                self.assertAlmostEqual(val, root[name, "released"], places=8)
            if name == "catalogue_frequency":
                self.assertAlmostEqual(np.exp(val), 1.0300965, delta=1e-4)
            if name == "moving":
                self.assertAlmostEqual(val, root["separation5", "released"], delta=0.0005)

    def test_resolved_pair_geometry(self):
        from resolved_check import track
        from peak_test import compute

        rows = read("resolved_pairs.tsv")
        screen = read("resolved_screening.tsv")
        fits = read("resolved_check.tsv")
        scans = read("resolved_transits.tsv")
        flags = read("peak_flags.tsv")
        sel = {r["primary_id"]: r for r in read("pair_selection.tsv")}
        self.assertEqual(len(screen), 21)
        self.assertEqual(len(rows), 20)
        self.assertEqual(len(set(r["wds"] for r in rows)), 6)
        self.assertEqual({int(r["rank"]) for r in fits}, {2, 5, 8, 10})
        self.assertEqual(
            {r["primary_id"] for r in fits},
            {r["primary_id"] for r in screen if r["bracket"] == "1"},
        )
        for r in rows:
            s = sel[r["primary_id"]]
            u = float(r["year"]) - 2017.5
            theta = np.deg2rad(float(r["pa_deg"]))
            rho = float(r["sep_mas"])
            de = rho * np.sin(theta) - float(s["east_mas"]) - u * float(s["east_rate"])
            dn = rho * np.cos(theta) - float(s["north_mas"]) - u * float(s["north_rate"])
            self.assertLess(float(r["offset_arcsec"]), 5)
            self.assertAlmostEqual(np.hypot(de, dn), float(r["vector_error_mas"]), places=9)
        for r in fits:
            i = r["primary_id"]
            p = track([u for u in rows if u["primary_id"] == i])
            for k in p:
                self.assertAlmostEqual(p[k], float(r[k]), places=8)
            f = [a for a in flags if a["primary_id"] == i]
            t = [a for a in scans if a["primary_id"] == i]
            z = compute(t, f, p)
            for k, col in (
                ("released", "released"),
                ("images", "speckle_all"),
                ("flag_rule", "speckle_flag"),
            ):
                self.assertAlmostEqual(z[k], float(r[col]), places=9)
