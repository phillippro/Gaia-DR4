"""Consistency checks that span the survey's stellar census, orbit fits and forward models."""
import unittest

import numpy as np
import pandas as pd

from audit import INPUT, BANDS, GROUPS
from model import NAMES
from test_results import results, row, check_rates


class SurveyControls(unittest.TestCase):
    def test_gilbert_classes(self):
        import gilbert

        d = gilbert.tables()["classes"]
        q = results("gilbert_systems")
        np.testing.assert_array_equal(q.source_id, d.source_id)
        np.testing.assert_array_equal(q.paper_type, d.paper_type)
        self.assertEqual(
            (len(q), q.released.sum(), q.zero.sum(), q.in_mass.sum()), (252, 169, 157, 162)
        )
        self.assertTrue(q.published.all())
        sub = q[q.in_mass]
        self.assertEqual(sub.group.value_counts().to_dict(), dict(low=67, mid=90, high=5))
        for name in ("all", "G", "S"):
            z = sub if name == "all" else sub[sub.paper_type.eq(name)]
            p = row("gilbert_periods", paper_type=name, periods="gold")
            self.assertEqual((p.n, p.central), (len(z), z.fit_band.eq("centre").sum()))
            mu = 0.0
            for _, cell in z.groupby(["paper_type", z.distance_pc.le(100.0)]):
                delta = np.log10(
                    cell.days.to_numpy()[None, :] / cell.nominal_days.to_numpy()[:, None]
                )
                mu += np.mean(np.abs(delta) < 0.1125, axis=1).sum()
            self.assertAlmostEqual(p.expected, mu, places=8)
            self.assertLess(p.n_high, 8)
        a = row("gilbert_periods", paper_type="all", periods="zero_gold")
        b = row("gilbert_periods", paper_type="all", periods="zero_oo")
        self.assertEqual(a.n, b.n)
        self.assertEqual(a.n, 102)

    def test_gilbert_densities(self):
        import gilbert
        import gilbert_response as gr
        from native import MJ

        data = gilbert.tables()
        # Integrate the exact two functions independently in every supplied bin.
        ep, gw = np.polynomial.legendre.leggauss(96)
        e = gr.LIMIT * (1 + ep[None, :]) / 2.0
        for name in gr.VARIANTS[1:]:
            q = gr.Curve(data, name)
            d = data[q.axis]
            m = np.sqrt(d.low * d.high).to_numpy()[:, None]
            w = q.weight(m if q.axis == "mass" else MJ * m, 1.0, e)
            np.testing.assert_allclose(w @ (0.5 * gw), 1.0, atol=1.0e-11, rtol=1.0e-11)
            np.testing.assert_allclose((w * e) @ (0.5 * gw), q.mu, atol=1.0e-11, rtol=1.0e-11)
            for m, h in [(2.0, 1.4), (50.0, 0.6)]:
                self.assertTrue(np.all(q.weight(m, h, e) > 0))
        self.assertEqual(len(gr.basis()), 10)

    def test_gilbert_simulations(self):
        import gilbert_response as gr

        z = results("gilbert_models")
        self.assertEqual(len(z), 2 * 2 * 3 * len(gr.KEYS) * len(gr.VARIANTS))
        self.assertTrue(np.isfinite(z.relative_test).all())
        p = results("physical_profiles")
        p = p[(p.method == "combined") & (p["empty"] == p.case.eq("survey"))]
        for (case, noise, fold), a in z[z.variant == "flat"].groupby(["case", "noise", "holdout"]):
            name = "full" if fold == -1 else "sky" + str(fold)
            b = p[(p.case == case) & (p.noise == noise) & (p.fold == name)].set_index("comparison")
            self.assertEqual(len(a), len(gr.KEYS))
            score = b.loc[a.law, "score"] - b.at["flat_standard", "score"]
            np.testing.assert_allclose(score, a.relative_test, rtol=1.0e-7, atol=5.0e-7)
        a = results("gilbert_recovery")
        self.assertEqual(len(a), 4 * 9 * len(gr.VARIANTS))
        self.assertTrue((a.p_selected >= a.p_correct).all())
        for r in a[(a.case == "survey") & (a.variant == "flat")].itertuples():
            b = row(
                "volume_efficiency", companion="planets", noise=r.noise, group=r.group, band=r.band
            )
            self.assertAlmostEqual(r.p_correct, b.p_correct_P, places=10)
        link = {
            "flat_standard": "flat",
            "1400_x2": "period_1400_x2",
            "nominal_x2": "linear_x2",
            "nominal_x5": "linear_x5",
            "2p7au_x2": "radius_x2",
        }
        b = results("gilbert_prediction")
        self.assertEqual(len(b), 4 * len(gr.VARIANTS) * len(gr.KEYS))
        for case, name, fit in [
            ("target", "target_matched", "peak_predictions"),
            ("target", "target_residual", "peak_predictions"),
            ("survey", "survey", "volume_peaks"),
            ("survey", "survey_residual", "volume_peaks"),
        ]:
            noise = "residual" if name.endswith("_residual") else "synthetic"
            full = results(fit)
            for law, target in link.items():
                y = full[(full.experiment == name) & (full.truth == target)].set_index("group")
                o = row("gilbert_prediction", case=case, variant="flat", noise=noise, law=law)
                for group in GROUPS:
                    self.assertAlmostEqual(o[group], y.at[group, "mode"], places=6)
                self.assertAlmostEqual(o.central, y.centre.sum(), places=7)

    def test_pipeline_probabilities(self):
        a = results("volume_nss_probabilities")
        self.assertEqual(len(a), 3 * 4 * 7)
        for (label, g), tab in a.groupby(["distance", "group"]):
            d = tab.set_index("outcome")
            q = d.loc[["both", "oo_only", "nss_only", "neither"]]
            self.assertAlmostEqual(q.fraction.sum(), 1.0)
            self.assertEqual(q.events.sum(), q.denominator.iloc[0])
            self.assertEqual(d.loc["either", "events"], q.events.iloc[:3].sum())
            np.testing.assert_allclose(d.fraction, d.events / d.denominator)
            self.assertTrue(d.lo.lt(d.hi).all())
            self.assertTrue(d.omit_min.le(d.fraction + 1.0e-11).all())
            self.assertTrue(d.omit_max.ge(d.fraction - 1.0e-11).all())
            self.assertEqual(
                d.loc["oo_given_nss", "denominator"], q.events.both + q.events.nss_only
            )
            self.assertEqual(d.loc["nss_given_oo", "denominator"], q.events.both + q.events.oo_only)
            if label == "all":
                o = row("volume_nss_overlap", case="sig5", group=g)
                for k, n in q.iterrows():
                    self.assertEqual(n.events, o[k])
                    self.assertEqual(n.denominator, o.stars)
            else:
                self.assertTrue((q.denominator < 339385).all())
        s = a.groupby(["distance", "group", "outcome"]).events.sum()
        pd.testing.assert_series_equal(s.loc["all"], s.loc["near"] + s.loc["far"])

    def test_velocity_geometry(self):
        from orbit_integrals import line_of_sight
        from velocity import predict, amplitude, kepler, TAU, AUYR, YEAR

        rng = np.random.default_rng(8231)
        size = 64
        q = np.linalg.qr(rng.normal(size=(size, 3, 3)))[0]
        q[0] = np.eye(3)
        a = rng.uniform(0.005, 1.0, size)
        (A, B, C), (F, G, H) = (q * a[:, None, None]).transpose(1, 2, 0)[:2]
        c, h = line_of_sight(A, B, F, G, a)
        np.testing.assert_allclose(c * h, C * H, atol=1.0e-14)
        np.testing.assert_allclose(c * c, C * C, atol=1.0e-14)
        np.testing.assert_allclose(h * h, H * H, atol=1.0e-14)
        p = rng.uniform(100.0, 8000.0, size)
        e = np.linspace(0.0, 0.9, size)
        phi = rng.uniform(0.0, TAU, size)
        orbit = np.stack((p, e, phi, c, h))
        days = rng.uniform(-1300.0, 1300.0, 34)

        def shift(t):
            M = TAU * t[None, :] / p[:, None] - phi[:, None]
            E = kepler(M, e[:, None])
            return c[:, None] * (np.cos(E) - e[:, None]) + h[:, None] * np.sqrt(
                1.0 - e[:, None] ** 2
            ) * np.sin(E)

        dv = (shift(days + 0.0001) - shift(days - 0.0001)) / 0.0002 * YEAR * AUYR
        v = predict(days, orbit)
        np.testing.assert_allclose(v, dv, rtol=1.0e-5, atol=2.0e-7)
        sqrt = np.sqrt(1.0 - e ** 2)
        np.testing.assert_allclose(
            amplitude(orbit),
            TAU * YEAR * AUYR * a * np.sqrt(1.0 - q[:, 2, 2] ** 2) / (p * sqrt),
            atol=1.0e-10,
        )
        x = np.linspace(-np.pi, np.pi, 5001)
        z = kepler(x, 0.9)
        np.testing.assert_allclose(np.sin(z - 0.9 * np.sin(z)), np.sin(x), atol=2.0e-12)

    def test_velocity_groups(self):
        from velocity import combine, squares, compare
        from velocity_inputs import RV_OUTLIER

        self.assertEqual(RV_OUTLIER, (1, 4, 5, 6, 9, 11, 13, 15))
        times = np.array([0.0, 1.0, 4.0, 5.0, 15.0, 35.0, 75.0, 80.0, 90.0])
        rv = np.arange(len(times), dtype=float)
        err = np.arange(1.0, 1.0 + len(times))
        y, var, pred = combine(times, rv, err, np.stack((rv, -rv)))
        self.assertEqual(len(y), 7)
        self.assertAlmostEqual(y[0], np.average(rv[:3], weights=err[:3] ** -2))
        self.assertAlmostEqual(var[0], 1.0 / np.sum(err[:3] ** -2))
        np.testing.assert_allclose(y, -pred[1])
        r = rv ** 2 + np.sin(rv)
        w = err ** -2
        q, delete = squares(r, w)
        values = []
        for i in range(len(w)):
            rem = np.arange(len(w)) != i
            u, v = r[rem], w[rem]
            values.append(v @ ((u - np.average(u, weights=v)) ** 2))
        self.assertAlmostEqual(delete, min(values))
        self.assertGreater(q, delete)
        l, a = compare(y + 23.0, var, pred, 0.3)
        m, b = compare(y - 43.0, var, -pred, 0.3)
        self.assertAlmostEqual(a["min_q"], 0.0)
        np.testing.assert_allclose(l, m)
        np.testing.assert_allclose(l[0], l[1])
        np.testing.assert_allclose(l, -np.log(2.0) + np.logaddexp(0.0, -2 * a["q_const"]))
        # Reversing only some transits is not a valid node reflection.
        pred[:, ::2] *= -1.0
        self.assertGreater(compare(y, var, pred, 0.3)[1]["min_q"], 0.0)

    def test_velocity_coverage(self):
        d = results("velocity_sources")
        self.assertEqual(d.source_id.nunique(), 609)
        self.assertEqual(d.epochs.sum(), 24712)
        self.assertEqual(d.valid.sum(), 24163)
        self.assertEqual(d.used.sum(), 24149)
        self.assertEqual(d.cu4.gt(0).sum(), 191)
        self.assertTrue((d.used <= d.valid).all() and (d.valid <= d.epochs).all())
        self.assertEqual(d.both_valid.sum(), 77)
        self.assertEqual(set(d.loc[d.double, "both_valid"]), {29, 48})
        self.assertTrue(d.loc[d.double, "target"].isna().all())
        self.assertTrue(d.loc[d.double, "survey"].ge(1.0).all())

    def test_velocity_results(self):
        from velocity import FLOORS, THRESHOLD, MIN_VISITS

        a = results("velocity_prediction")
        self.assertEqual(len(a), 909 * len(FLOORS))
        self.assertEqual(a.source_id.nunique(), 609)
        self.assertFalse(a.duplicated(["case", "source_id", "setting"]).any())
        flagged = results("velocity_review")
        self.assertEqual((len(flagged), flagged.source_id.nunique()), (12, 11))
        self.assertEqual(flagged.in_both_reviews.sum(), 2)
        self.assertEqual(flagged.reason.eq("spectral_pair").sum(), 2)
        review = a[a.setting.eq("reference") & (a.double | a.discrepant)]
        np.testing.assert_array_equal(np.sort(review.source_id), np.sort(flagged.source_id))
        self.assertTrue(a.tested.eq(a.visits >= MIN_VISITS).all())
        q = a[a.tested]
        self.assertTrue(q.delete_tail.lt(THRESHOLD).eq(q.discrepant).all())
        self.assertTrue((q.min_delete_q <= q.min_q + 1.0e-9).all())
        self.assertTrue((q.maximum <= 1.0 + 1.0e-9).all() and (q.ess <= q.distinct + 1.0e-6).all())
        self.assertTrue(q["update"].eq(q.stable & ~q.discrepant & ~q.double).all())
        self.assertFalse(a.loc[~a.tested, "update"].any())
        for case, n in [("survey", 448), ("target", 461)]:
            for spec in FLOORS:
                x = a[(a.case == case) & (a.setting == spec)]
                self.assertEqual(len(x), n)
                cut = x.discrepant | x.double
                rec = row("velocity_summary", case=case, setting=spec, group="all")
                self.assertEqual(rec.joint_cut, cut.sum())
                self.assertEqual(rec.enough, x.tested.sum())
                self.assertEqual(rec.updated, x["update"].sum())
                self.assertEqual(row("velocity_omissions", design=case, case=spec).n, n - cut.sum())
            t = row("velocity_trend", case=case, method="include_rvs")
            self.assertEqual(t.stars, n)
            self.assertEqual(
                t.updated,
                row("velocity_summary", case=case, setting="reference", group="all").updated,
            )
            self.assertTrue(t.ratio_lo < t.ratio < t.ratio_hi)

    def test_each_stellar_group(self):
        from audit import MJ, observed

        nearby = results("volume_detections")
        nearby["distance_pc"] = 1000.0 / nearby.parallax
        z = results("local_shuffle")
        self.assertEqual(len(z), 24)
        for name, subset in [("target", observed()), ("survey", nearby)]:
            # Enumerate the donor population explicitly, once for each receiving star.
            d = subset.reset_index(drop=True)
            same = np.equal.outer(*([d.mass_mj.ge(10.0).to_numpy()] * 2))
            reg = np.searchsorted([100.0, 200.0], d.distance_pc, side="right")
            same &= np.equal.outer(reg, reg)
            m = d.host_msun.to_numpy()
            r = (
                (d.days.to_numpy()[None, :] / 365.25) ** 2
                * (m + d.mass_mj.to_numpy() / MJ)[:, None]
            ) ** (1.0 / 3.0)
            delta = abs(np.log10(r / (2.7 * m[:, None])))
            for section in z[z.case == name].itertuples():
                q = (
                    np.ones(len(d), bool)
                    if section.group == "all"
                    else d.group.eq(section.group).to_numpy()
                )
                central = delta < section.width
                mu = ((central & same).sum(1) / same.sum(1))[q].sum()
                self.assertEqual(int(q.sum()), section.n)
                self.assertEqual(np.diag(central)[q].sum(), section.central)
                self.assertAlmostEqual(mu, section.expected, places=8)
                self.assertTrue(section.lo <= section.median <= section.hi)
                self.assertTrue(0.0 < section.upper <= 1.0)
                if section.group != "all":
                    self.assertGreaterEqual(section.max_upper, section.upper)
        q = results("volume_fine")
        self.assertTrue(q.scaled_lo.le(q.median_scaled_radius).all())
        self.assertTrue(q.scaled_hi.ge(q.median_scaled_radius).all())
        self.assertTrue(q[list(BANDS)].sum(1).eq(q.n).all())
        for label, n in [("OO", 448), ("NSS", 837)]:
            d = q[(q.pipeline == label) & q.primary]
            self.assertEqual((len(d), d.n.sum(), d.parent.sum()), (8, n, 339385))

    def test_local_predictions(self):
        z = results("local_prediction")
        self.assertFalse(z.duplicated(["case", "noise", "law", "metric", "group"]).any())
        self.assertTrue(z.replicates.eq(8192).all())
        self.assertTrue(z.lo.le(z["median"]).all() and z.hi.ge(z["median"]).all())
        self.assertTrue(z.lower.between(0.0, 1.0).all() and z.upper.between(0.0, 1.0).all())
        self.assertTrue((z.upper + z.lower > 1.0).all())
        for (case, g), d in z.groupby(["case", "group"]):
            q = row("local_shuffle", case=case, group=g, width=0.075)
            self.assertTrue(d.n.eq(q.n).all())
            self.assertTrue(d.loc[d.metric == "centre", "observed"].eq(q.central).all())
            self.assertTrue(d.groupby(["noise", "law"]).size().eq(3).all())
            self.assertTrue(d.groupby("metric")["observed"].nunique().eq(1).all())

    def test_historical_reference(self):
        from baseline_inputs import saved
        from baseline_native import hip_projection, reference

        a, b = saved()
        self.assertEqual((len(a), a.target.count(), a.survey.count(), len(b)), (57, 35, 46, 6839))
        self.assertLess(a.sep_arcsec.max(), 0.002)
        self.assertGreater(a.second_arcsec.min(), 17.0)
        np.testing.assert_array_equal(a.index, a.gaia_source_id)
        for _, h in a.iterrows():
            x, L, V = reference(h)
            self.assertTrue(np.linalg.eigvalsh(V).min() > 0.0 and L.min() > 24.0)
            # Invert the earlier-position transform and recover the published HGCA displacement.
            t = np.array([h.epoch_ra_gaia - h.epoch_ra_hip, h.epoch_dec_gaia - h.epoch_dec_hip])
            xg = 3.6e6 * np.array(
                [(h.gaia_ra - h.ra0) * np.cos(np.deg2rad(h.dec0)), h.gaia_dec - h.dec0]
            )
            np.testing.assert_allclose((xg - L * x) / t, [h.pmra_hg, h.pmdec_hg], atol=1.0e-6)
            s = b[b.hip_id.eq(h.hip_id)]
            _, u, v, B = hip_projection(h, s)
            t = s.epoch.values
            test = (0.4 + t) * u + (0.5 - 0.5 * t) * v + s.pf.values
            np.testing.assert_allclose(
                B @ test,
                [0.4 + h.epoch_ra_hip - 1991.25, 0.5 - 0.5 * (h.epoch_dec_hip - 1991.25)],
                atol=1.0e-8,
            )

    def test_historical_draws(self):
        from baseline import MODES, WIDE

        a = results("baseline_stars")
        s = results("baseline_scaling")
        g = results("baseline_coverage")
        self.assertEqual((len(g), g.source_id.nunique()), (57, 57))
        self.assertEqual((len(a), len(s)), (81 * len(MODES), 2 * len(MODES)))
        self.assertFalse(a.duplicated(["source_id", "case", "variant"]).any())
        self.assertTrue(a.p_wide.between(0.0, 1.0).all() and (a.p_wide <= a.p_in + 1.0e-8).all())
        self.assertTrue(a.period.between(a.period_lo, a.period_hi).all())
        self.assertTrue(a.ess.ge(1.0 - 1.0e-8).all())
        self.assertTrue(a.max_run_shift.ge(0).all())
        self.assertTrue(s[s.variant == "dr4"][["diff", "diff_lo", "diff_hi"]].eq(0).all().all())
        self.assertTrue(s.replicates.eq(4096).all())
        for tag, n, k in (("target", 461, 35), ("survey", 448, 46)):
            r = row("baseline_omission", case=tag)
            self.assertEqual((r.n, r.omitted), (n - k, k))
            self.assertTrue(s.loc[s.case == tag, "matched"].eq(k).all())
            q = a[a.case == tag].pivot(index="source_id", columns="variant", values="log_gain")
            np.testing.assert_allclose(q.dr4, q.joint)
        u = g.loc[g.source_id.eq(WIDE)].iloc[0]
        self.assertEqual((u.hip_id, u.target, u.survey), (109601, True, False))
        r = a[(a.source_id == WIDE) & (a.variant == "joint")].iloc[0]
        self.assertGreater(r.ess, 1000.0)
        self.assertLess(r.run_discrepancy, 0.05)

    def test_motion_invariance(self):
        z = results("motion_pairs")
        self.assertEqual(len(z), 23184)
        self.assertFalse(z.duplicated(["case", "star", "block", "trial", "noise"]).any())
        x = results("motion_recovery")
        for (case, noise), b in z.groupby(["case", "noise"]):
            n = 461 if case == "target" else 1471
            self.assertEqual((b.star.nunique(), len(b)), (n, 6 * n))
            self.assertTrue(b.true_mj.ge(5.0).all() and b.true_mj.lt(20.0).all())
            y = row("motion_recovery", case=case, noise=noise, group="all", selection="all")
            self.assertEqual(y.changed, b.changed.sum())
            self.assertEqual(y.masks_changed, b.bits.ne(b.bits_moved).sum())
            self.assertAlmostEqual(y.p_accurate, np.average(b.accurate, weights=b.weight), places=8)
            self.assertAlmostEqual(
                y.p_accurate_moved, np.average(b.accurate_moved, weights=b.weight), places=8
            )
        for key in ("selected", "accurate"):
            np.testing.assert_array_equal(
                x[key + "_moved"] - x[key], x[key + "_gained"] - x[key + "_lost"]
            )

    def test_orbit_jacobian(self):
        from precision import columns

        r = np.random.default_rng(122406)
        t, psi, pf = r.uniform(-2.5, 2.5, (3, 100))
        for ecc in (0.001, 0.4, 0.89):
            v = np.array([2.0, -3.0, 12.0, -15.0, 5.0, 1842.2, ecc, 1.1, 0.4, -0.2, 0.7, 1.2])
            analytic = columns(t, psi, pf, v, True)
            h = 3.0e-6 * np.maximum(1.0, abs(v))
            perturbed = [
                columns(t, psi, pf, v + delta) - columns(t, psi, pf, v - delta)
                for delta in np.diag(h)
            ]
            np.testing.assert_allclose(
                np.array(perturbed).T / (2.0 * h), analytic, rtol=2.0e-6, atol=1.0e-8
            )

    def test_legacy_survey(self):
        import legacy

        h, p, x = legacy.read()
        self.assertEqual((len(h), h.in_range.sum(), h.dwarf.sum()), (719, 576, 546))
        self.assertEqual((h.archive_n.sum(), len(x), x.recovered.sum()), (719000, 90654, 53727))
        self.assertEqual(h.unique_indices.sum(), 719000)
        obs = results("legacy_counts")
        response = results("legacy_recovery")
        self.assertEqual(len(obs), 2 * 4 * 3 * 7)
        self.assertEqual(len(response), len(obs))
        self.assertTrue(obs.hosts.add(obs.without_candidate).eq(obs.stars).all())
        self.assertTrue(obs.known.add(obs.revision).eq(obs.companions).all())
        np.testing.assert_allclose(response.selected / response.trials, response.p_selected)
        self.assertTrue((response.selected <= response.accurate).all())
        self.assertTrue((response.accurate <= response.recovered).all())
        self.assertTrue((response.lower <= response.upper).all())
        self.assertTrue(response.replicates.eq(4096).all())
        # Use an independent mask on the public projected mass and separation.
        x = x[x.dwarf]
        v = x[x.inj_au.between(5.0, 20.0, inclusive="left")]
        recovered = (
            v.recovered
            & (v.rec_period / v.inj_period).between(0.95, 1.05)
            & v.fit_mj.ge(5.0)
            & v.fit_mj.lt(20.0)
        )
        spec = dict(sample="dwarf", group="all", mass_low=5, mass_high=20, region="au5_20")
        a = row("legacy_recovery", **spec)
        self.assertEqual((len(v), recovered.sum()), (a.trials, a.selected))
        b = row("legacy_counts", **spec)
        self.assertEqual((b.companions, b.hosts, b.inside), (5, 5, 4))
        self.assertEqual(obs[obs.group.eq("low")].companions.sum(), 0)
        c = results("legacy_overlap")
        self.assertEqual((c.host.nunique(), c.agree5.sum(), c.agree20.sum()), (22, 9, 10))
        e = c[c.agree20]
        self.assertTrue((abs(e.days_rv / e.days_cui - 1.0) <= 0.2).all())
        z = results("legacy_orbits")
        z = z[z.dwarf & z.region.eq("au5_20")]
        self.assertEqual((len(z), z.cui_match20.sum()), (5, 3))
        self.assertEqual(z.loc[z.mass_med.ge(10.0), "name"].astype(int).item(), 68988)

    def test_cui_inventory(self):
        import cui

        d = results("cui_orbits")
        self.assertEqual((len(d), d.host.nunique(), d.source_id.nunique()), (55, 54, 54))
        self.assertEqual(d.source_id.dtype, np.dtype("int64"))
        self.assertTrue(d.dr3_mas.lt(1.0).all() and d.dr4_arcsec.lt(0.04).all())
        self.assertEqual(d.loc[d.changed_id, "host"].tolist(), ["HD127124", "HD186265"])
        self.assertTrue(d.loc[d.changed_id, "mass"].gt(100.0).all())
        self.assertEqual(set(d.loc[d.duplicated("host", keep=False), "host"]), {"HD30177"})
        for field in ("mass", "q", "e", "au", "years"):
            self.assertTrue(d[field].between(d[field + "_lo"], d[field + "_hi"]).all())
        self.assertEqual(
            set(d.loc[d.nearby, "source_id"]),
            set(d.source_id) & set(results("volume_detections").source_id),
        )
        for k in cui.CHOICES:
            p = d[k + "_days"]
            self.assertTrue(p.notna().equals(d[k + "_present"]))
            for t in [5, 20]:
                expected = abs(p / (365.25 * d.years) - 1.0) <= t / 100.0
                np.testing.assert_array_equal(expected, d[k + "_" + str(t)])
                self.assertTrue(d.loc[expected, "source_id"].is_unique)
        for x in results("cui_counts").itertuples():
            if x.inside:
                q = d[
                    (d.au_lo >= x.au_low)
                    & (d.au_hi < x.au_high)
                    & (d.mass_lo >= x.mass_low)
                    & (d.mass_hi < x.mass_high)
                ]
            else:
                q = d[
                    (d.au >= x.au_low)
                    & (d.au < x.au_high)
                    & (d.mass >= x.mass_low)
                    & (d.mass < x.mass_high)
                ]
            self.assertEqual(
                (x.n, x.hosts, x.eligible, x.nearby),
                (len(q), q.host.nunique(), q.eligible.sum(), q.nearby.sum()),
            )
            self.assertEqual(
                (x.present, x.within5, x.within20),
                tuple(q[x.sample + "_" + s].sum() for s in ["present", "5", "20"]),
            )
            if len(q):
                self.assertAlmostEqual(x.eccentricity, q.e.mean())
        for lo, hi, n, m, a, b in [(5, 10, 10, 13, 0.335, 0.285), (10, 20, 8, 5, 0.506, 0.290)]:
            q = row("cui_eccentricity", mass_low=lo, mass_high=hi, inside=False)
            self.assertEqual((q.inner, q.outer), (n, m))
            self.assertAlmostEqual(q.inner_mean, a, places=3)
            self.assertAlmostEqual(q.outer_mean, b, places=3)
        restricted = row("cui_eccentricity", mass_low=10, mass_high=20, inside=True)
        self.assertEqual((restricted.inner, restricted.outer), (5, 2))

    def test_wide_interval(self):
        q = results("wide_counts")
        self.assertTrue(q[["inner", "reference", "wide", "beyond"]].sum(1).eq(q.n).all())
        s = results("wide_sources")
        self.assertTrue(s.au.between(5.0, 20.0, inclusive="left").all())
        for key, n in [("target", 461), ("survey", 448), ("nss", 837)]:
            d = q[q.case.eq(key)]
            self.assertEqual((d.n.sum(), d.wide.sum()), (2 * n, 2 * (s.case == key).sum()))
        a = results("wide_profiles")
        self.assertTrue((a.expected_wide <= a.expected_selected).all())
        self.assertTrue((a.largest <= a.at_least_one + 1.0e-8).all())
        self.assertTrue((a.at_least_one <= a.expected_wide + 1.0e-8).all())
        z = results("wide_recovery")
        self.assertTrue((z.max_injected_au < 8.85).all())
        self.assertTrue((z.selected_wide_p5 <= z.selected_wide).all())
        self.assertTrue((z.selected_wide <= z.selected).all())
        self.assertTrue((z.selected <= z.admitted).all())
        self.assertTrue(z.selected_wide.eq(z.injected_in_interval).all())
        self.assertTrue(z.groupby(["case", "noise"]).all_fitted_wide.nunique().eq(1).all())

    def test_guard(self):
        z = results("volume_orbit_profiles")
        self.assertEqual((len(z), z.source_id.nunique(), z.original.sum()), (726, 726, 448))
        self.assertTrue(z.loc[z.original, "refit_match"].all())
        self.assertTrue(set(z.source_id[z.original]) == set(results("volume_detections").source_id))
        self.assertEqual(list(z.loc[~z.refit_match, "source_id"]), [5934548937901889408])
        self.assertTrue(z.n.ge(z.n_epochs).all())
        p = z[["centre_and_selected", "inner_and_selected", "outer_and_selected"]].sum(1)
        self.assertTrue((p <= z.in_mass + 1.0e-9).all() and z.in_mass.between(0.0, 1.0).all())
        q = results("volume_orbit_scaling")
        self.assertEqual((len(q), q.replicates.min()), (7, 4096))
        self.assertTrue(q.ratio_median.between(q.ratio_lo, q.ratio_hi).all())
        self.assertEqual(row("volume_orbit_scaling", case="matching_refit").n_possible, 725)

    def test_precision(self):
        z = results("precision_audit")
        self.assertEqual((len(z), z.source_id.nunique(), z.match.sum()), (1168, 1168, 1167))
        np.testing.assert_allclose(z.period, z.published_period, rtol=1.0e-6)
        np.testing.assert_allclose(z.local_mass_function, z.ref_mass_function, rtol=1.0e-5)
        d = results("precision_steps").sort_values("step")
        self.assertEqual((len(d), d.source_id.nunique()), (6, 1))
        z = d.iloc[0]
        self.assertAlmostEqual(z.native_snr, z.local, places=6)
        self.assertLess(z.local, 5.0)
        self.assertGreater(z.published, 5.0)
        self.assertGreater(z.analytic, 5.0)
        np.testing.assert_allclose(d.native_snr.iloc[-2:], z.analytic, rtol=2.0e-5)
        v = results("precision_derivatives")
        self.assertEqual((len(v), v.source_id.nunique()), (72, 12))
        np.testing.assert_allclose(
            v.native_snr[v.step.eq(1.0e-4)], v.analytic[v.step.eq(1.0e-4)], rtol=2.0e-4
        )
        wide = v[v.source_id == 1898472649751867264].sort_values("step").iloc[0]
        self.assertTrue(wide.native_snr > 5.0 and wide.published > 5.0 and wide.analytic < 5.0)
        q = results("precision_scaling")
        for name, n in (("survey", 448), ("target", 461)):
            u = q[q.case == name].sort_values("threshold")
            self.assertEqual(u.n.iloc[0], n)
            self.assertTrue((u.n + u.excluded).eq(n).all() and u.n.is_monotonic_decreasing)
        b = results("precision_response")
        for _, g in b.groupby(["case", "noise", "group", "band"]):
            h = g.sort_values("threshold")
            self.assertTrue(
                h.selected.is_monotonic_decreasing and h.accurate.is_monotonic_decreasing
            )
            self.assertTrue((h.p_accurate <= h.p_selected + 1.0e-11).all())

    def test_intact_regime(self):
        from intact_native import cohort

        x = cohort()
        self.assertFalse(x.admitted.any())
        z = pd.read_parquet(INPUT / "volume" / "intact.parquet")
        self.assertEqual(len(z), 63504)
        self.assertEqual(set(x.star), set(z.star))
        self.assertTrue(z.groupby("star").size().eq(48).all())
        self.assertTrue(z.solution.notna().equals(z.admitted))
        a = results("intact_efficiency")
        each = a.groupby(["group", "band"])
        self.assertTrue(each.n.nunique().eq(1).all() and each.stars.nunique().eq(1).all())
        self.assertTrue((a.accurate <= a.strict_agreement).all())
        self.assertTrue((a.strict_agreement <= a.catalogue_agreement).all())
        self.assertTrue((a.catalogue_agreement <= a.admission).all())
        self.assertTrue((a.accurate <= a.selected).all())
        k = a.set_index(["noise", "group", "band"])
        for r in results("intact_contrasts").itertuples():
            col = "p_" + r.metric
            actual = (
                k.at[("intact", r.group, r.band), col] - k.at[(r.reference, r.group, r.band), col]
            )
            self.assertAlmostEqual(actual, r.difference, places=8)

    def test_survey_transfer(self):
        a = results("volume_transfer")
        outcomes = ["missed", "warning", "below5", "above20", *BANDS]
        self.assertTrue(a[outcomes].sum(1).eq(a.trials).all())
        self.assertTrue(a[list(BANDS)].sum(1).eq(a.selected).all())
        np.testing.assert_allclose(a[[c + "_rate" for c in outcomes]].sum(1), 1.0)
        np.testing.assert_allclose(a[[c + "_rate" for c in BANDS]].sum(1), a.p_selected)
        self.assertTrue(a.groupby("noise").trials.sum().eq(73728).all())
        q = results("volume_efficiency")
        np.testing.assert_allclose(q.gain, q.p_selected - q.p_negative, atol=1.0e-10)
        for r in q[q.companion.eq("planets")].itertuples():
            s = a[a.noise.eq(r.noise) & a.group.eq(r.group) & a.true_mass.eq("5-20")]
            if r.band != "all":
                s = s[s.true_band == r.band]
            self.assertEqual((r.trials, r.selected), (s.trials.sum(), s.selected.sum()))
            self.assertAlmostEqual(r.p_selected, np.average(s.p_selected, weights=s.area), places=7)


class JointSurvey(unittest.TestCase):
    def test_rate_total(self):
        q = results("volume_true_mass")
        np.testing.assert_allclose(q[["p" + str(i) for i in range(9)]].sum(1), q.selected_weight)
        d = results("volume_normalization")
        keys = ["noise", "law", "group"]
        base = d[d.assumption == "paired"].set_index(keys).sort_index()
        np.testing.assert_allclose(q.groupby(keys).selected_weight.sum(), base.ps * base.n)
        self.assertTrue((d.f >= 0.0).all() and (d.f + d.u <= 1.0 + 1.0e-10).all())
        for col in ("ps", "f", "floor"):
            self.assertTrue((d[col + "_lo"] <= d[col + "_hi"]).all())
        keys += ["assumption"]
        z = results("volume_cells").groupby(keys).sum(numeric_only=True)
        ref = d.set_index(keys).sort_index()
        for x, y in (("deviance", "deviance"), ("predict", "predicted"), ("floor", "background")):
            np.testing.assert_allclose(z[x], ref[y], rtol=1.0e-8, atol=1.0e-9)
        u = results("volume_holdouts")
        for _, c in u.groupby(["axis", "noise", "law", "assumption"]):
            self.assertEqual((c.n.sum(), c.k.sum()), (339385, 448))

    def test_component_probabilities(self):
        q = results("volume_joint_response")
        self.assertEqual(len(q), 2 * 12 * 178)
        b = results("volume_cells")
        r = (
            b[b.law.eq("flat") & b.assumption.eq("paired")]
            .set_index(["noise", "stratum"])
            .sort_index()
        )
        for name, key in (("0", "ps"), ("empty", "p0"), ("twins", "pt")):
            f = q[q.model.astype(str).eq(name)].set_index(["noise", "stratum"]).sort_index()
            np.testing.assert_array_equal(f.observed, r.k)
            np.testing.assert_array_equal(f.stars, r.n)
            np.testing.assert_allclose(f.probability, r[key], rtol=1.0e-8, atol=1.0e-10)
        h = results("physical_selection")
        w = h[h.case.eq("survey")].set_index(["noise", "stratum"]).sort_index()
        for a, c in (("dark_flat", "ps"), ("empty", "p0"), ("twin", "pt")):
            np.testing.assert_allclose(w[a], r[c], rtol=1.0e-8, atol=1.0e-10)

    def test_joint_predict(self):
        u = results("volume_joint_holdouts")
        for (axis, noise, comp), d in u.groupby(["axis", "noise", "comparison"]):
            self.assertEqual(
                (d.stars.sum(), d.selected.sum(), d.measured_heavy.sum()), (339385, 448, 169)
            )
            self.assertTrue((d.predicted >= d.predicted_heavy).all())
            if axis == "mass":
                np.testing.assert_allclose(d.f_low, d.f_mid)
                np.testing.assert_allclose(d.f_low, d.f_high)
        z = results("volume_joint_adequacy")
        self.assertTrue(z.observed_selected.eq(448).all())
        np.testing.assert_allclose(z["tail"], (1 + z.exceed) / (1 + z.replicates))
        self.assertTrue(z.deviance.gt(0).all())
        q = results("volume_joint_fit")
        self.assertTrue((q.delta >= -1.0e-8).all())
        np.testing.assert_allclose(q.groupby("noise").delta.min(), 0.0, atol=1.0e-10)

    def test_thresholds(self):
        for kind in ("volume", "heavy", "intact", "volume_conditional", "volume_joint"):
            power = results(kind + "_power")
            required = 1024 if kind == "volume_joint" else 4096
            self.assertTrue(power.replicates.eq(required).all())
            check_rates(power)
            np.testing.assert_allclose(power[["wins_" + x for x in NAMES]].sum(1), 1.0, atol=1.0e-8)
            t = results(kind + "_critical")
            group = ["noise" if kind == "volume_joint" else "experiment", "test"]
            name = "guarded" if "guarded" in t else "critical"
            np.testing.assert_allclose(t.groupby(group).p95.transform("max"), t[name])
            if "perturbed" in t:
                u = t[~t.perturbed]
                np.testing.assert_allclose(u.groupby(group).p95.transform("max"), u.critical)
                self.assertTrue(t.guarded.ge(t.critical - 1.0e-8).all())
            a = results(kind + "_adequacy")
            np.testing.assert_allclose(a["tail"], (1.0 + a.exceed) / (1.0 + a.replicates))
        for r in results("volume_compatibility").query("height==1").itertuples():
            x = row("volume_conditional_adequacy", sample="internal", experiment=r.experiment)
            self.assertAlmostEqual(r.critical, x.feature_cut)
            self.assertAlmostEqual(r.observed, x.feature)
        z = results("heavy_transfer")
        np.testing.assert_allclose(z[["inside", "below", "above"]].sum(1), 1.0)

    def test_peak_predictions(self):
        for kind in ("heavy", "volume", "intact"):
            a = results(kind + "_peaks")
            b = results(kind + "_ratios")
            keys = ["experiment", "truth"]
            q = a.pivot(index=keys, columns="group", values="mode")
            np.testing.assert_allclose(q.high / q.low, b.set_index(keys).sort_index().ratio)
            for case, w in a.groupby("experiment"):
                n = (150 if case.startswith("target") else 169) if kind == "heavy" else 448
                np.testing.assert_allclose(w.groupby("truth").mean_counts.sum(), n)

    def test_orbit_weights(self):
        h = results("physical_stars")
        self.assertEqual((len(h), h.source_id.nunique()), (909, 609))
        self.assertFalse(h.duplicated(["case", "source_id"]).any())
        self.assertTrue(h.min_dark_eff.ge(1.0 - 1.0e-8).all())
        self.assertTrue(h.max_dark_weight.between(0.0, 1.0).all())
        q = results("physical_profiles")
        ref = q[q.comparison.eq("static")]
        np.testing.assert_allclose(ref.relative_evaluation, 0.0, atol=1.0e-10)
        self.assertTrue((q.training_regret >= -1.0e-8).all())
        self.assertTrue(q.index.is_unique)
        z = results("physical_predict")
        for case, n in (("target", 461), ("survey", 448)):
            d = z[z.case == case]
            self.assertTrue(d.detections.eq(n).all())
            self.assertTrue(d.folds[d.test == "sky"].eq(2).all())
            self.assertTrue(d.folds[d.test == "mass"].eq(3).all())
        d = q[q.common]
        np.testing.assert_allclose(d.fraction_low, d.fraction_mid)
        np.testing.assert_allclose(d.fraction_low, d.fraction_high)

    def test_period_coverage(self):
        v = results("time_window")
        counts = results("schedule_duration")
        self.assertEqual(len(counts), 12)
        self.assertEqual(len(v), 12 * 2 * 17)
        self.assertTrue((v.accurate <= v.selected).all() and (v.selected <= v.trials).all())
        self.assertTrue((v.p_accurate <= v.p_selection + 1.0e-10).all())
        self.assertTrue(v.p_coverage.between(0, 1).all())
        self.assertTrue((v[v.band == "2100-8000"].covered == 0).all())
        for name, n in [("target", 461), ("survey", 1536)]:
            z = counts[counts.case.eq(name) & counts.distance.eq("all")]
            self.assertEqual(int(z.stars.sum()), n)
            self.assertEqual(int(z.sufficient.sum()), n if name == "target" else n - 65)
        index = ["case", "group", "distance", "noise", "model", "band"]
        self.assertFalse(v.duplicated(index).any())
        q = v[(v.model == "linear") & (v.distance == "all")]
        for a in q.itertuples():
            if a.case == "survey":
                r = row(
                    "volume_efficiency",
                    noise=a.noise,
                    group=a.group,
                    band=a.band,
                    companion="planets",
                )
                self.assertAlmostEqual(a.p_accurate, r.p_correct_P, places=10)
            else:
                r = row("loss_steps", design="target", noise=a.noise, group=a.group, band=a.band)
                self.assertAlmostEqual(a.p_accurate, r.hit_rate, places=10)
            self.assertEqual((a.trials, a.selected), (r.trials, r.selected))
        x = v.set_index(index)
        a = results("time_window_difference")
        for r in a.itertuples():

            def read_choice(name):
                return x.loc[(r.case, r.group, r.distance, r.noise, name, r.band), "p_accurate"]

            self.assertAlmostEqual(
                read_choice(r.alternative) - read_choice("linear"), r.delta_accurate, places=10
            )
        key = ["case", "group", "distance", "noise"]
        points = v[v.model == "days"].groupby(key).trials.sum().reset_index()
        for r in points.itertuples():
            h = row("schedule_duration", case=r.case, group=r.group, distance=r.distance)
            self.assertEqual(r.trials, h.stars * (72 if r.case == "target" else 36))

    def test_heldout_decomposition(self):
        from score_parts import TERMS, FAMILIES, NREP

        cells = results("score_cells")
        fits = results("score_fits")
        res = results("score_resamples")
        part = results("score_parts")
        self.assertEqual(len(cells), 12 * 2 * len(FAMILIES))
        self.assertEqual(len(res), 2 * (NREP + 1) * len(FAMILIES))
        self.assertEqual(len(fits), 2 * 2 * 2 * len(FAMILIES))
        self.assertFalse(res.duplicated(["noise", "draw", "comparison"]).any())
        self.assertFalse(cells.duplicated(["noise", "stratum", "comparison"]).any())
        self.assertTrue((cells.half == cells.stratum % 2).all())
        for tab in [cells, res]:
            np.testing.assert_allclose(tab.total, tab.counts + tab.conditional, atol=2.0e-9)
            self.assertTrue(tab[tab.comparison == "static"][list(TERMS)].eq(0.0).all().all())
        for (noise, fam), a in cells.groupby(["noise", "comparison"]):
            self.assertEqual((a.selected.sum(), a.stars.sum()), (448, 339385))
            # Rebuild count contributions from held-out expected counts.
            b = cells[(cells.noise == noise) & (cells.comparison == "static")].sort_values(
                "stratum"
            )
            a = a.sort_values("stratum")
            p, q = [t.expected.to_numpy() / t.stars.to_numpy() for t in [a, b]]
            delta = a.selected * np.log(p / q) + (a.stars - a.selected) * (
                np.log1p(-p) - np.log1p(-q)
            )
            np.testing.assert_allclose(delta, a.counts, rtol=0, atol=1.0e-8)
            # Compare the new rate calculation with the original integrated score.
            old = row(
                "physical_predict",
                case="survey",
                method="combined",
                empty=True,
                test="sky",
                noise=noise,
                comparison=fam,
            )
            self.assertAlmostEqual(old.delta_log_score, a.total.sum(), places=7)
            for m in ("joint", "fixed"):
                v = fits[(fits.noise == noise) & (fits.model == m) & (fits.comparison == fam)]
                self.assertEqual((v.evaluation_stars.sum(), v.fold.nunique()), (448, 2))
                if m == "joint":
                    self.assertAlmostEqual(v.relative_evaluation.sum(), a.total.sum(), places=7)
            t = res[(res.noise == noise) & (res.comparison == fam)]
            self.assertEqual(len(t), NREP + 1)
            for name in TERMS:
                sim = t[t.draw != 0][name].to_numpy()
                h = part[
                    (part.noise == noise) & (part.comparison == fam) & (part.term == name)
                ].iloc[0]
                self.assertAlmostEqual(a[name].sum(), h["observed"], places=7)
                self.assertAlmostEqual(h.above, np.mean(sim > 1.0e-8), places=9)
                np.testing.assert_allclose(
                    [h.lo, h["median"], h.hi], np.quantile(sim, [0.025, 0.5, 0.975]), atol=1.0e-9
                )

    def test_peak_stress(self):
        from peak_stress import NREP

        s = results("peak_stress")
        d = results("peak_stress_checks")
        f = results("peak_stress_shares")
        keys = ["case", "noise", "eccentricity", "twins", "height", "width"]
        self.assertEqual(len(s), 30 * 7)
        self.assertEqual(len(d), 4 * len(s))
        self.assertEqual(len(f), 30 * 4 * 6)
        self.assertFalse(s.duplicated(keys).any())
        self.assertFalse(d.duplicated(keys + ["trend"]).any())
        self.assertFalse(f.duplicated(keys[:4] + ["subset", "stratum"]).any())
        self.assertTrue((s.replicates == NREP).all())
        self.assertTrue(((s.lo <= s["median"]) & (s["median"] <= s.hi)).all())
        self.assertTrue(s.at_or_below.between(0, NREP).all())
        np.testing.assert_allclose(s.mode_high / s.mode_low, s.ratio, rtol=1.0e-10)
        self.assertTrue(f.share.between(0.0, 1.0).all())
        np.testing.assert_allclose(f.share * f.observed, f.twin_count, rtol=1.0e-10)
        targets = f[f.case == "target"]
        np.testing.assert_allclose(targets.share, targets.twins)
        checks = d.groupby(keys)
        self.assertTrue(checks.size().eq(4).all())
        q = s.set_index(keys).sort_index()
        np.testing.assert_allclose(checks.p95.max(), q.critical, rtol=1.0e-10)
        np.testing.assert_allclose(checks.error.max(), q.worst_rejection, rtol=1.0e-10)
        np.testing.assert_allclose(checks.val_tail.max(), q.largest_tail, rtol=1.0e-10)
        np.testing.assert_allclose((d.val_exceed + 1) / (NREP + 1), d.val_tail, atol=1.0e-10)
        np.testing.assert_array_equal(q.crosses, (q.loss > q.critical + 1.0e-8).astype(int))

    def test_stress_reduces_to_reference(self):
        s = results("peak_stress")
        z = s[(s.twins == 0) & s.eccentricity.eq("flat") & s.width.isin([0.0, 0.075])]
        self.assertEqual(len(z), 12)
        for a in z.itertuples():
            target = a.case == "target"
            synth = a.noise == "synthetic"
            tag = (
                ("target_matched" if synth else "target_residual")
                if target
                else ("survey_distance" if synth else "survey_distance_residual")
            )
            t = row(
                "compatibility" if target else "volume_compatibility",
                experiment=tag,
                height=a.height,
            )
            self.assertAlmostEqual(a.loss, t.observed, places=7)
            if target or synth:
                v = row(
                    "peak_recovery" if target else "volume_ratios",
                    experiment=tag,
                    truth="flat" if a.height == 1 else "linear_x%d" % a.height,
                )
                self.assertAlmostEqual(a.ratio, v.ratio, places=9)
                self.assertAlmostEqual(a.data_ratio, v.observed_ratio_approx, places=9)
        cell = results("volume_cells")
        f = results("peak_stress_shares")
        for noise in ("synthetic", "residual"):
            z = cell[(cell.noise == noise) & (cell.law == "flat") & (cell.assumption == "none")]
            predicted = (z.pt * z.n).groupby(z.stratum // 2).sum()
            for u in (0.001, 0.005):
                share = f[
                    (f.noise == noise)
                    & (f.twins == u)
                    & (f.case == "survey")
                    & (f.subset == "all")
                    & (f.eccentricity == "flat")
                ].sort_values("stratum")
                np.testing.assert_allclose(u * predicted, share.twin_count, rtol=1.0e-10)


if __name__ == "__main__":
    unittest.main()
