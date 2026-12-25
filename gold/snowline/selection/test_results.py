"""End-to-end checks on the stored orbit solutions and released tables."""
import unittest

import numpy as np
import pandas as pd

import audit
import balance
import joint
import guard
import mass_checks
import model
import overlap
import power
from audit import INPUT, OUTPUT, GROUPS, BANDS


def results(name):
    return pd.read_csv(OUTPUT / (name + ".tsv"), sep="\t", float_precision="round_trip")


def row(name, **keys):
    a = results(name)
    for k, v in keys.items():
        a = a[a[k].eq(v)]
    if len(a) != 1:
        raise ValueError((name, keys, len(a)))
    return a.iloc[0]


def check_rates(frame):
    # The moving score dominates the linear score. Their independently
    # calibrated thresholds can reverse the order of the exceedance rates.
    n = frame.replicates.to_numpy()
    for test in ("linear", "moving", "feature"):
        if test == "feature" and "feature_rate" not in frame:
            continue
        rate = frame[test + "_rate"].to_numpy()
        assert np.all(np.isfinite(rate) & (rate >= 0) & (rate <= 1))
        # Preserve the exact integer number of successes after tabulation.
        k = np.rint(n * rate)
        np.testing.assert_allclose(k, n * rate, rtol=0, atol=1e-7)
        # Independent check of the 95% Wilson interval on each count.
        z = 1.959963984540054
        x = k + z * z / 2
        w = z * np.sqrt(k * (1.0 - k / n) + z * z / 4)
        np.testing.assert_allclose(frame[test + "_lo"], (x - w) / (n + z * z), atol=2e-10, rtol=0)
        np.testing.assert_allclose(frame[test + "_hi"], (x + w) / (n + z * z), atol=2e-10, rtol=0)


class Observations(unittest.TestCase):
    def test_real_coverage(self):
        example = set(pd.read_csv(INPUT / "checks/refit_check.tsv", sep="\t").source_id)
        hip = set(pd.read_csv(INPUT / "hip_reference.tsv", sep="\t").source_id)
        shared = set(pd.read_csv(INPUT / "overlap.tsv", sep="\t").source_id)
        self.assertEqual(len(example | hip | shared), 1256)
        self.assertEqual(len(hip & shared), 58)
        direct = results("overlap_validation")
        self.assertTrue(direct.n.eq(direct.matched_admissions).all())
        self.assertTrue(direct.accepted.eq(direct.matched_masks).all())
        self.assertLess(direct.max_period_rel.max(), 1.0e-6)
        self.assertLess(row("overlap_validation", scope="screened").max_mag_difference, 1.0e-6)

    def test_real_posteriors(self):
        z = results("orbit_stability")
        p = pd.read_parquet(INPUT / "orbit_draws.parquet")
        self.assertEqual((len(z), p.source_id.nunique(), len(p)), (20, 5, 20480))
        self.assertTrue(z.native_ess.ge(300).all())
        np.testing.assert_allclose(z[["p_" + g for g in BANDS]].sum(1), 1, atol=1.0e-10)
        self.assertTrue((z.p_centre_and_fit <= z.p_fit_mass).all())
        self.assertTrue((z.p_centre_and_fit <= z.p_centre).all())
        h = row("orbit_stability", hip=98397, prior="frequency", host_assumption="adopted")
        self.assertEqual(h.fit_band, "inner")
        self.assertEqual(audit.band(h.nss_days, h.host_msun, 6.490371).item(), "centre")
        self.assertTrue(p.groupby("source_id").size().eq(4096).all())
        f = (p.a0_mas / p.parallax_mas) ** 3 / (p.days / 365.25) ** 2
        np.testing.assert_allclose(f, p.mass_function_msun, rtol=1.0e-10)

    def test_cohort_partition(self):
        q = results("pipeline_overlap")
        self.assertTrue(((q.oo_only + q.nss_only + q.both) == q.union).all())
        self.assertTrue(((q.oo_only + q.both) == q.oo).all())
        self.assertTrue(((q.nss_only + q.both) == q.nss).all())
        self.assertTrue(q.loc[q.selection.ne("hip_all_mass"), "neither"].isna().all())
        x = row("pipeline_overlap", selection="hip_all_mass", group="all")
        self.assertEqual((x.both, x.oo_only, x.nss_only, x.neither), (25, 41, 95, 1003))
        u = results("pipeline_funnel")
        self.assertTrue((u[list(BANDS)].sum(1) == u.n).all())
        self.assertEqual(
            row("pipeline_funnel", pipeline="OO", stage="mass_only", group="high").outer, 0
        )
        self.assertEqual(
            row("pipeline_funnel", pipeline="NSS", stage="clean", group="high").outer, 1
        )
        a = results("pipeline_changes")
        self.assertTrue((a.oo_centre + a.gained - a.lost == a.nss_centre).all())

    def test_reselection(self):
        x = mass_checks.possible()
        m, k = mass_checks.recut(x, x.M1.to_numpy())
        np.testing.assert_allclose(m, x.om, rtol=1.0e-11)
        self.assertTrue(np.array_equal(k, x.base))
        h = np.linspace(0.5, 1.6, 1000)
        fm = np.geomspace(1.0e-10, 10.0, 1000)
        m = overlap.invert(fm, h) / audit.MJ
        np.testing.assert_allclose(m ** 3 / (h + m) ** 2, fm, rtol=1.0e-10)
        s = results("stellar_scales")
        self.assertTrue((s.n == 461 + s.joined - s.left).all())
        self.assertEqual(row("stellar_scales", case="gold_where_available").n, 465)
        r = row("apparent_scaling", sample="primary")
        self.assertAlmostEqual(r.alpha, row("stellar_scales", case="baseline").alpha, places=7)
        self.assertTrue(np.all(results("stellar_scatter").replicates == 4096))

    def test_actual_frames(self):
        a = results("dr4_sources")
        self.assertEqual((len(a), a.source_id.nunique()), (1760, 1760))
        self.assertTrue(a.admitted.eq(a.bits.ge(0)).all())
        for tag, total, n, unflagged, selected, transits in [
            ("candidates", 461, 461, 461, 461, 39814),
            ("fields", 1299, 101, 91, 3, 100189),
        ]:
            q = row("dr4_census", sample=tag, group="all")
            self.assertEqual(
                (q.stars, q.admitted, q.unflagged, q.as_archived, q.usable),
                (total, n, unflagged, selected, transits),
            )
            self.assertEqual((q.agree, q.absent), (total, total - n))
            self.assertLess(q.max_relative_period, 1.0e-6)
        r = results("nss_verified")
        self.assertEqual(len(r), 421)
        self.assertTrue(r.source_id.is_unique)
        self.assertLess(r.period_error_rel.max(), 1.0e-8)
        self.assertLess(results("dr4_epoch_check").maximum.max(), 1.0e-7)
        for name in ("target", "field", "validation", "edge", "wide"):
            t = pd.read_parquet(INPUT / "dr4" / (name + "_epochs.parquet"))
            m = pd.read_parquet(INPUT / "dr4" / (name + "_real.parquet"))
            self.assertFalse(t.duplicated(["source_id", "transit_id"]).any())
            self.assertTrue(m.admitted.equals(m.solution.notna()))
            self.assertTrue(t.error.gt(0.0).all())
            self.assertTrue(
                np.array_equal(
                    m.set_index("source_id").n.sort_index(),
                    t.groupby("source_id").size().sort_index(),
                )
            )

    def test_candidate_profiles(self):
        import orbit_uncertainty

        a, p, e, pi, fm = orbit_uncertainty.data(INPUT / "dr4")
        self.assertEqual(p.shape, (461, 2048))
        u = results("orbit_profiles").set_index("source_id")
        self.assertTrue(a.index.equals(u.index))
        self.assertEqual((u.extended.sum(), u.ess.lt(300).sum()), (100, 0))
        np.testing.assert_allclose(u[["prob_" + b for b in BANDS]].sum(axis=1), 1.0)
        np.testing.assert_allclose(u[["joint_" + b for b in BANDS]].sum(axis=1), u.prob_mass)
        v = row("orbit_membership", subset="all")
        self.assertAlmostEqual(u.prob_centre.sum(), v.centre, places=6)
        self.assertAlmostEqual(u.prob_mass.sum(), v.mass_in, places=6)
        t = results("orbit_scaling")
        self.assertTrue(t.replicates.eq(4096).all())
        for name in ("alpha", "ratio", "delta", "retained"):
            self.assertTrue(t[name + "_median"].between(t[name + "_lo"], t[name + "_hi"]).all())

    def test_stellar_catalogues(self):
        q = results("host_estimators")
        self.assertEqual(
            (len(q), q.M_nss.count(), q.mass_flame.count(), q.mass_flame_spec.count()),
            (461, 410, 461, 365),
        )
        for name, count in [("M_nss", 410), ("mass_flame", 461), ("mass_flame_spec", 365)]:
            origin = row("independent_scaling", case=name + "_paired_reference")
            new = row("independent_scaling", case=name + "_paired_replaced")
            self.assertEqual((origin.n, new.n), (count, count))
            self.assertAlmostEqual(new.ratio, new.mode_high / new.mode_low, places=8)
        r = row("independent_scaling", case="mass_flame_complete_cases")
        self.assertEqual((r.n, r.joined, r.absent_from_original), (475, 24, 10))
        r = row("boundary_sensitivity", case="corrected")
        self.assertEqual((r.n, r.joined, r.left), (459, 2, 4))

    def test_replay(self):
        a = row("pilot_transfer", group="all", band="all")
        self.assertEqual(
            (a.trials, a.ref_synthetic, a.proxy_accepted, a.proxy_selected),
            (11974, 1146, 1149, 910),
        )
        self.assertEqual((a.proxy_p5, a.ref_synthetic_p5, a.proxy_both_p5), (807, 790, 538))
        by = results("pilot_regions")
        self.assertEqual(len(by), 12)
        self.assertEqual(by.proxy.sum(), a.proxy_accepted)
        self.assertEqual(by.empirical_p5.sum(), a.ref_empirical_p5)


class CountedPopulation(unittest.TestCase):
    def test_expanded_window(self):
        m = results("expanded_membership")
        self.assertEqual((len(m), m.source_id.nunique(), m.original.sum()), (916, 916, 461))
        self.assertTrue(m.profile_ess.ge(300).all())
        for key in ("adopted", "flame"):
            z = m.dropna(subset=["pass_" + key])
            self.assertTrue(z["pass_" + key].between(0, 1).all())
            self.assertTrue((z["central_" + key] <= z["pass_" + key]).all())
        counts = results("expanded_counts").set_index("sample")
        for subset, n in [("target", 461), ("edge", 109), ("wide", 346)]:
            h = m.loc[m.subset.eq(subset)]
            self.assertEqual(len(h), n)
            self.assertEqual(counts.loc[subset, "n"], n)
            for key in ("adopted", "flame"):
                self.assertAlmostEqual(h["pass_" + key].sum(), counts.loc[subset, key], places=6)
            p = pd.read_parquet(
                INPUT
                / "dr4"
                / ("draws.parquet" if subset == "target" else subset + "_draws.parquet"),
                columns=["source_id"],
            )
            self.assertEqual(set(p.source_id), set(h.source_id))
            self.assertTrue(p.groupby("source_id").size().eq(2048).all())
        q = results("expanded_scaling")
        self.assertEqual((len(q), q.replicates.min()), (9, 4096))
        for k in ("ratio", "alpha", "joined", "left", "delta"):
            self.assertTrue(q[k + "_median"].between(q[k + "_lo"], q[k + "_hi"]).all())

    def test_sampling_frame(self):
        import volume

        d = volume.parent()
        z = d.loc[d.eligible]
        self.assertEqual((len(d), len(z)), (504113, 339385))
        self.assertEqual([z.group.eq(g).sum() for g in GROUPS], [166657, 103232, 69496])
        a = volume.sample()
        self.assertEqual((len(a), a.source_id.nunique()), (1536, 1536))
        self.assertTrue(a.groupby("stratum").size().eq(128).all())
        np.testing.assert_allclose(a.groupby("stratum").weight.sum(), z.groupby("stratum").size())
        for k, t in z.groupby("stratum"):
            self.assertEqual(
                set(a.loc[a.stratum.eq(k), "source_id"]),
                set(t.nsmallest(128, ["random_index", "source_id"]).source_id),
            )
        sky = results("volume_parent_sky")
        self.assertTrue(sky.queried.eq(sky.received).all())
        self.assertEqual((len(sky), sky.eligible.sum(), sky.sampled.sum()), (12, 339385, 1536))

    def test_retention(self):
        d = results("volume_trial_hosts")
        self.assertEqual((len(d), d.source_id.nunique(), d.n.sum()), (1536, 1536, 108000))
        self.assertTrue(d.covered.eq(d.n.ge(13) & d.visibility.ge(12)).all())
        self.assertTrue(d.loc[~d.covered, "status"].eq("insufficient_coverage").all())
        self.assertFalse(d.loc[~d.covered, "admitted"].any())
        c = row("volume_coverage", group="all", distance="all")
        self.assertEqual((c["empty"], c.short, c.few_groups, c.covered), (48, 17, 3, 1468))
        self.assertEqual((c.admitted, c.unflagged, c.selected), (145, 124, 2))
        self.assertAlmostEqual(c.p_covered, np.average(d.covered, weights=d.weight))

    def test_injection_coverage(self):
        d = results("volume_trial_hosts").set_index("star")
        for name, n in [("field", 192), ("twins", 144)]:
            t = pd.read_parquet(
                INPUT / "volume" / (name + ".parquet"), columns=["star", "admitted", "status"]
            )
            self.assertEqual(set(t.star), set(d.index))
            self.assertTrue(t.groupby("star").size().eq(n).all())
            rejected = t.loc[t.star.isin(d.index[~d.covered])]
            self.assertFalse(rejected.admitted.any())
            self.assertTrue(rejected.status.eq("insufficient_coverage").all())

    def test_catalogue_join(self):
        import volume_catalogue

        ids, cat = volume_catalogue.release()
        self.assertEqual((len(ids), len(set(cat.index))), (4141690, len(cat)))
        r = row("release_mass_guard")
        self.assertEqual(
            (r.selected, r.corrected, r.enter, r.leave, r.entered_outside_guard),
            (461, 459, 2, 4, 0),
        )
        selected = results("volume_detections")
        self.assertTrue(selected.source_id.is_unique)
        self.assertTrue(selected.mass_mj.ge(5).all() and selected.mass_mj.lt(20).all())
        self.assertTrue(cat.loc[selected.source_id, "flag_bits"].eq(0).all())
        h = row("volume_census", case="primary", group="all")
        self.assertEqual(
            (h.stars, h.selected, h.overlap),
            (339385, len(selected), selected.candidate_overlap.sum()),
        )
        a = results("volume_census")
        self.assertTrue(a.stars.eq(a.admitted + a.absent).all())
        self.assertTrue(a.selected.eq(a[list(BANDS)].sum(1)).all())
        self.assertTrue(a.rate_per_10000.between(a.lo_per_10000, a.hi_per_10000).all())
        r = results("volume_stratum_counts")
        self.assertEqual((len(r), r.N.sum(), r.selected.sum()), (12, 339385, len(selected)))
        q = results("volume_scaling")
        np.testing.assert_allclose(q.ratio, q.mode_high / q.mode_low, rtol=1.0e-8)

    def test_published_overlap(self):
        q = row("volume_nss_check")
        self.assertEqual((q.n, q.hosts, q.overlap, q.TI), (107344, 65595, 617, 62584))
        self.assertLess(
            max(q.max_period_relative, q.max_amplitude_relative, q.TI_max_relative), 1.0e-6
        )
        p = results("volume_nss_pairs")
        self.assertTrue(p.source_id.is_unique)
        r = row("volume_nss_overlap", case="sig5", group="all")
        self.assertEqual((len(p), p.nss_selected.sum(), p.selected.sum()), (r.union, 837, r.OO))
        self.assertEqual(
            set(p.loc[p.selected, "source_id"]), set(results("volume_detections").source_id)
        )
        a = results("volume_nss_overlap")
        self.assertTrue((a.NSS + a.OO - a.both == a.union).all())
        self.assertTrue((a.union + a.neither == a.stars).all())
        b = results("volume_nss_agreement")
        self.assertTrue((b.agree5 <= b.agree20).all() and (b.agree20 <= b.both).all())
        self.assertTrue(b.nss_centre.eq(b.oo_centre + b.gained - b.lost).all())

    def test_replay_reference(self):
        p = results("matched_replay")
        self.assertTrue(p[["disagree", "p5_disagree", "control_disagree"]].eq(0).all().all())
        for noise, n, hit, keep in [("synthetic", 1146, 790, 653), ("empirical", 918, 656, 517)]:
            t = row("matched_replay", noise=noise, group="all", band="all")
            self.assertEqual(
                (t.n, t.stars, t.admitted, t.hit5, t.selected_hit), (11974, 735, n, hit, keep)
            )
            self.assertEqual(t.negative_selected, 0)

    def test_release_reference(self):
        q = results("release_verification")
        self.assertTrue(q.recorded.eq(q.release).all() and q.mask_agree.eq(q.recorded).all())
        v = q.loc[q["sample"].ne("candidate_union")]
        self.assertTrue(v.stars.eq(v.matching).all() and v.mask_agree.eq(v.masks_known).all())
        self.assertLess(q.period_relative_max.max(), 1.0e-6)
        self.assertLess(q.mass_function_max.max(), 1.0e-5)
        c = row("release_verification", sample="candidate_union")
        self.assertEqual((c.stars, c.recorded, c.matching), (109140, 89542, 89542))
        self.assertLess(c.mass_relative_max, 1.0e-6)

    def test_retained_transits(self):
        z = results("epoch_retention")
        self.assertEqual(len(z), 8)
        self.assertTrue(
            z.retained.eq(z.usable - z.clipped).all() and z.verified.eq(z.published).all()
        )
        self.assertLess(z.max_period_delta.max(), 1.0e-6)
        self.assertLess(z.max_mass_function_delta.max(), 1.0e-5)
        self.assertEqual((z.published - z.matched_masks).sum(), 1)
        self.assertEqual(row("epoch_retention", sample="surveyextra").matched_masks, 251)
        k = row("epoch_retention", sample="target")
        self.assertEqual((k.stars, k.admitted, k.usable, k.retained), (461, 461, 39814, 39801))

    def test_stellar_estimates(self):
        v = results("volume_stellar_coverage")
        self.assertTrue((v.stars == v.present + v.missing).all() and v.high_snr.le(v.present).all())
        z = results("volume_stellar_scaling")
        self.assertTrue((z.n == z.n_low + z.n_mid + z.n_high).all())
        self.assertTrue((z.n == z.common + z.joined).all() and (z.common + z.left).eq(448).all())
        np.testing.assert_allclose(z.ratio, z.mode_high / z.mode_low)
        for name, present, changed, n in [("XP", 338754, 129, 479), ("RVS", 276735, 98, 421)]:
            r = row("volume_stellar_coverage", provider=name, sample="primary")
            self.assertEqual((r.stars, r.present), (339385, present))
            s = row("volume_stellar_scaling", case=name + "_paired_changed")
            t = row("volume_stellar_scaling", case=name + "_paired_original")
            self.assertEqual((s.changed_group, s.n), (changed, t.n))
            self.assertEqual(row("volume_stellar_scaling", case=name + "_recut").n, n)

    def test_hrd_screen(self):
        q = row("volume_hrd_check")
        self.assertEqual(
            (q.rows, q.unique_stars, q.ESA_stars, q.max_abs_difference), (31648, 30819, 303, 0)
        )
        a = results("volume_screened_sources")
        self.assertEqual(
            (len(a), a.source_id.nunique(), a.selected.sum(), a.nss_ref.sum()), (873, 873, 448, 837)
        )
        self.assertTrue(a.prob20.dropna().between(0.0, 1.0).all())
        for label, flag in (("OO", "selected"), ("NSS", "nss_ref")):
            t = a[a[flag]]
            for code, mask in (
                ("HRD_available", t.prob20.notna()),
                ("HRD_090", t.prob20.ge(0.9)),
                ("HRD_090_or_missing", t.prob20.ge(0.9) | t.prob20.isna()),
                ("published", t.published),
                ("working_list", t.working),
            ):
                s = row("volume_screens", pipeline=label, screen=code, group="all")
                self.assertEqual((s.candidates, s.n), (len(t), mask.sum()))
        self.assertEqual(row("volume_membership", sample="GOLD").published_hosts, 701)

    def test_upper_interval(self):
        d = results("heavy_counts")
        self.assertTrue(d.n.eq(d[list(BANDS)].sum(1)).all())
        for name, n in (("target", 150), ("survey", 169), ("nss", 371)):
            q = row("heavy_observed", case=name)
            u = d.loc[d.case.eq(name)]
            self.assertEqual((q.n, u.n.sum(), u.centre.sum()), (n, n, q.central))
            self.assertAlmostEqual(q.ratio, q.mode_high / q.mode_low)
            self.assertAlmostEqual(q.nominal_ratio, q.nominal_high / q.nominal_low)


class Algorithms(unittest.TestCase):
    def test_varying_probabilities(self):
        rng = np.random.default_rng(3311)
        p = np.array([[[0.0, 0.0, 1.0], [0.25, 0.75, 0.0]], [[1.0, 0.0, 0.0], [0.35, 0.15, 0.5]]])
        n = np.array([8, 13])
        a = guard.multinomial_matrix(rng, np.repeat(p, 10000, axis=0), n).reshape(2, 10000, 2, 3)
        self.assertTrue(np.all(a.sum(axis=-1) == n))
        np.testing.assert_allclose(a.mean(1), n[None, :, None] * p, atol=0.055)

    def test_joint_score(self):
        # Use a deliberately small bank with two mixture fractions.
        rng = np.random.default_rng(9112)
        q = np.repeat(np.arange(6), 30)
        host = np.array([0.7, 0.9, 1.15])[q // 2]
        m = rng.uniform(5, 20, len(host))
        p = np.exp(rng.uniform(np.log(100), np.log(8000), len(host)))
        d = pd.DataFrame(
            dict(
                host_msun=host,
                stratum=q,
                true_days=p,
                true_mj=m,
                true_e=rng.uniform(0, 0.9, len(q)),
                period_days=p * rng.uniform(0.95, 1.05, len(q)),
                eccentricity=rng.uniform(0, 1.0, len(q)),
                fit_mj=m,
                area=rng.uniform(0.01, 1.0, len(q)),
            )
        )
        twins = d.assign(period_days=d.period_days * 1.6)
        bank = joint.Bank(d, twins, priors=("standard",), fractions=(0.0, 0.3))
        self.assertEqual(bank.logp.shape, (8072, 168))
        law = joint.Joint(d)
        self.assertEqual(
            joint.codes(
                pd.DataFrame(
                    dict(
                        period_days=[699, 700, 2000],
                        fit_mj=[10, 8, 9],
                        eccentricity=[0.3, 0.4, 0.39],
                    )
                )
            ).tolist(),
            [2, 5, 24],
        )
        y = model.draw_surveys(rng, law.prob(model.LAW["flat"]), np.repeat(15, 6), 12)
        score = joint.scores(bank, y)
        for i, line in enumerate(y):
            top = bank.best(line, 0.5)
            for name in ("linear", "moving"):
                v = 2 * (bank.logp[top[name]] - bank.logp[top["static"]]) @ line
                self.assertAlmostEqual(max(0.0, v), score[name][i], places=8)
        self.assertTrue(np.all(score["moving"] >= score["linear"] - 1.0e-10))

    def test_per_host_weights(self):
        h = pd.DataFrame(dict(group=np.repeat(GROUPS, 9), sensitivity=np.arange(27)))
        k = np.repeat(np.arange(27), np.arange(1, 28))
        q = balance.normalize(h, k, "host", np.ones(len(k)))
        np.testing.assert_allclose(np.bincount(k, q), 1.0)
        for n in [1, 2, 4, 8]:
            p = balance.normalize(h, k, n, np.arange(len(k)) + 0.01)
            self.assertAlmostEqual(p.sum(), len(h))
            self.assertTrue((p > 0).all())

    def test_held_out_sky(self):
        d = model.attach_strata(audit.observed(), "target", True)
        self.assertEqual(d.half.nunique(), 2)
        self.assertEqual(d.donor_id.nunique(), 461)
        self.assertTrue(d.groupby("donor_id").half.nunique().eq(1).all())
        self.assertEqual(int((d.donor_id == d.source_id).sum()), 461)
        previous = audit.frame(proxy=True).query("design=='target'")
        self.assertEqual(previous.donor_id.nunique(), 444)
        self.assertEqual(int((previous.donor_id == previous.source_id).sum()), 5)
        self.assertEqual(
            joint.counts(joint.catalogue()).sum(1).tolist(), [105, 105, 82, 81, 44, 44]
        )


class NativeArchive(unittest.TestCase):
    def test_all_profile_keys(self):
        sizes = {
            "hip": 223488,
            "dr4/field": 249408,
            "replay": 23948,
            "target": 88512,
            "dr4/twins": 66384,
            "nearby": 37248,
            "dr4/target": 177024,
            "dr4/replay": 47896,
            "volume/field": 294912,
            "volume/twins": 221184,
        }
        self.assertEqual(sum(sizes.values()), 1430004)
        keys = ["star", "block", "trial", "noise"]
        for tag, n in sizes.items():
            a = pd.read_parquet(
                INPUT / (tag + ".parquet"),
                columns=keys
                + [
                    "injected",
                    "true_days",
                    "true_mj",
                    "true_e",
                    "admitted",
                    "bits",
                    "fit_mj",
                    "period_days",
                    "area",
                ],
            )
            self.assertEqual(len(a), n, tag)
            self.assertEqual(int(a.injected.sum()), n // 2)
            self.assertFalse(a.duplicated(keys + ["injected"]).any())
            self.assertTrue(np.array_equal(a.bits.ge(0), a.admitted))
            s = a[a.injected]
            neg = a[~a.injected]
            self.assertTrue(np.array_equal(s[keys], neg[keys]))
            self.assertTrue(neg.true_mj.isna().all())
            self.assertTrue(s.true_days.gt(0).all())
            if tag.endswith("/twins"):
                self.assertTrue(s.true_mj.gt(100.0).all())
                area = s.groupby(["star", "block", "noise"]).area.sum()
                np.testing.assert_allclose(area, np.log(80))
            if tag == "nearby":
                b = pd.read_parquet(
                    INPUT / "hip.parquet",
                    columns=keys + ["injected", "true_days", "true_mj", "true_e"],
                )
                b = b[b.injected & b.block.eq(0) & b.noise.eq("synthetic")]
                self.assertTrue(
                    np.array_equal(
                        s[["star", "trial", "true_days", "true_mj", "true_e"]].values,
                        b[["star", "trial", "true_days", "true_mj", "true_e"]].values,
                    )
                )

    def test_transfer_counts(self):
        a = results("transfer")
        codes = ["missed", "bit4", "other_warning", "zero_under5", "zero_over20", *BANDS]
        self.assertTrue((a[codes].sum(1) == a.trials).all())
        self.assertTrue((a[list(BANDS)].sum(1) == a.selected).all())
        np.testing.assert_allclose(a[[c + "_prob" for c in codes]].sum(1), 1.0, atol=1.0e-10)
        np.testing.assert_allclose(
            a[[c + "_prob" for c in BANDS]].sum(1), a.prob_selected, atol=1.0e-10
        )
        self.assertTrue((a.selected_p5 <= a.selected).all())
        self.assertTrue((a.prob_selected_p5 <= a.prob_selected + 1.0e-12).all())
        b = results("trial_counts")
        flags = results("warning_masks")
        for rec in b[b.group.eq("all") & b.input.eq("all")].itertuples():
            w = a[a.design.eq(rec.design) & a.noise.eq(rec.noise)]
            q = flags[
                flags.design.eq(rec.design) & flags.noise.eq(rec.noise) & flags.kind.eq("injected")
            ]
            self.assertEqual(rec.trials, w.trials.sum())
            self.assertEqual(rec.admitted, q.admitted.sum())
            self.assertEqual(rec.selected, w.selected.sum())
            self.assertEqual(rec.selected, q.loc[q.bits.eq(0), "fit5_20"].sum())
            self.assertAlmostEqual(
                rec.selected_rate, np.average(w.prob_selected, weights=w.area), places=9
            )
        self.assertTrue((b.admitted + b.missed == b.trials).all())

    def test_losses(self):
        q = results("loss_steps")
        a = results("transfer")
        for r in q.itertuples():
            x = a[
                a.design.eq(r.design)
                & a.noise.eq(r.noise)
                & a.group.eq(r.group)
                & a.true_band.eq(r.band)
                & a.true_mass.eq("5-20")
            ].iloc[0]
            self.assertEqual(r.trials, x.trials)
            self.assertEqual(r.triage + r.other_rejection, x.missed)
            self.assertEqual(r.matched, x[r.band])
            self.assertAlmostEqual(r.selected_rate, x.prob_selected, places=9)
        p = results("paired_rates")
        self.assertEqual(len(p), 54)
        self.assertTrue((p.donors <= p.stars).all())
        np.testing.assert_allclose(p.centre - p.outer, p.difference, atol=1.0e-10)

    def test_donor_check(self):
        d = results("cadence_transfer")
        self.assertTrue(d.both.le(d.exact).all())
        self.assertTrue(d.both.le(d.nearby).all())
        np.testing.assert_allclose(d.nearby_rate - d.exact_rate, d.delta, atol=1.0e-10)
        n = row("cadence_transfer", group="all", case="all", event="selected")
        self.assertEqual((n.trials, n.stars, n.donors), (18624, 1164, 1071))
        h = pd.read_csv(INPUT / "nearby.tsv", sep="\t")
        self.assertFalse(h.donor_id.isin(h.source_id).any())
        with np.load(INPUT / "nearby.npz", allow_pickle=False) as z:
            self.assertTrue(np.array_equal(np.diff(z["offsets"]), h.n))
            self.assertTrue((z["sigma"] > 0).all())


class SearchValidation(unittest.TestCase):
    def test_likelihood_families(self):
        for name in ("power", "conditional_power", "fold_rotation_detail"):
            q = results(name)
            self.assertTrue((q.replicates == 4096).all())
            check_rates(q)
            self.assertTrue(q.linear_rate.between(0.0, 1.0).all())
            np.testing.assert_allclose(
                q[["wins_" + k for k in model.NAMES]].sum(1), 1, atol=1.0e-11
            )
            self.assertTrue((q.linear_lo <= q.linear_rate + 1.0e-10).all())
            self.assertTrue((q.linear_hi >= q.linear_rate - 1.0e-10).all())
            self.assertTrue(q.min_stratum_ess.gt(0).all())
        d = results("power")
        self.assertEqual(set(d.experiment), set(power.EXPERIMENTS))
        self.assertEqual(set(d.scale), {1, 2, 4})
        ref = d[d.experiment.eq(power.PRIMARY) & d.scale.eq(1)]
        self.assertEqual(len(ref), len(model.LAWS))
        f = results("fold_rotation")
        self.assertEqual(set(f.split), {"ABC", "ACB", "BAC", "BCA", "CAB", "CBA"})
        s = row("fold_rotation", split="ABC")
        for law in ("linear_x2", "linear_x5", "linear_peak_only", "flat", "period_1400_x2"):
            self.assertAlmostEqual(s[law], ref.loc[ref.truth.eq(law), "linear_rate"].item())

    def test_calibration_guard(self):
        s = results("guard_rates")
        d = s[s.validation.eq("full") & s.test.eq("linear")].sort_values("truth")
        p = results("power")
        t = p[p.experiment.eq(power.PRIMARY) & p.scale.eq(1)].sort_values("truth")
        self.assertTrue(np.array_equal(d.truth, t.truth))
        np.testing.assert_allclose(d.original_rate, t.linear_rate, rtol=1.0e-12)
        self.assertTrue((s.guarded_rate <= s.original_rate).all())
        v = results("guard_thresholds")
        self.assertTrue((v.guarded >= v.original).all())
        np.testing.assert_allclose(v.guarded, v.groupby("test").p95.transform("max"))

    def test_null_cuts(self):
        for table, group in [
            ("critical_values", ["experiment", "scale", "test"]),
            ("conditional_critical", ["experiment", "test"]),
            ("joint_critical", ["test"]),
        ]:
            a = results(table)
            self.assertTrue((a.critical >= a.p95).all())
            np.testing.assert_allclose(a.groupby(group).p95.transform("max"), a.critical)
            k = 40 if table == "joint_critical" else 10
            self.assertTrue(a[a.test.eq("linear")].groupby(group).size().eq(k).all())
        for table in ("adequacy", "conditional_adequacy"):
            a = results(table)
            np.testing.assert_allclose(a["tail"], (1 + a.exceed) / (1 + a.replicates))
            self.assertTrue((a.deviance > 0).all())
            self.assertTrue((a.moving >= a.linear - 1.0e-9).all())

    def test_diagnostics(self):
        a = results("cell_diagnostics")
        for name, g in a.groupby("model"):
            self.assertEqual(g.observed.sum(), 461)
            self.assertAlmostEqual(g.predicted.sum(), 461.0, places=6)
        r = row("adequacy", experiment="target_matched", sample="internal")
        self.assertAlmostEqual(
            a.loc[a.model.eq("best_training"), "deviance"].sum(), r.deviance, places=6
        )
        a = row("independence")
        b = row("shuffle_checks", strata="relative_sensitivity")
        self.assertAlmostEqual(a.deviance, b.deviance, places=7)
        self.assertLess(abs(a["tail"] - b["tail"]), 0.025)

    def test_imposing_feature(self):
        c = results("compatibility")
        self.assertEqual(len(c), 35)
        self.assertIn("target_residual", set(c.experiment))
        for r in c.loc[c.amplitude.eq(0)].itertuples():
            a = row("conditional_adequacy", experiment=r.experiment, sample="internal")
            self.assertAlmostEqual(a.feature, r.observed, places=6)
            self.assertAlmostEqual(a.feature_cut, r.critical, places=6)
        self.assertTrue((c.max_validation_tail >= c.min_validation_tail).all())
        self.assertTrue((c.crosses == (c.observed > c.critical + 1e-8).astype(int)).all())

    def test_weighting(self):
        b = results("host_weighting")
        p = results("peak_predictions")
        w = b[b.level.eq("2") & b["sample"].eq("all")]
        self.assertGreater(len(w), 2)
        for r in w.itertuples():
            q = p[p.experiment.eq(power.PRIMARY) & p.truth.eq(r.law)]
            self.assertEqual(q.shape[0], 3)
            for g in GROUPS:
                self.assertAlmostEqual(
                    q.loc[q.group.eq(g), "mode"].item(), getattr(r, "mode_" + g), places=5
                )
        coverage = results("host_coverage")
        self.assertEqual(coverage[coverage["sample"].eq("all")].n.sum(), 461)
        self.assertEqual(coverage[coverage["sample"].eq("any")].none.sum(), 0)
        self.assertEqual(results("host_support").source_id.nunique(), 461)

    def test_joint_predictions(self):
        t = results("joint_holdouts")
        p = results("joint_predictions")
        for (axis, cap, key), g in p.groupby(["axis", "max_twin", "comparison"]):
            self.assertEqual(len(g), 461)
            self.assertEqual(g.source_id.nunique(), 461)
            s = t[t.axis.eq(axis) & t.max_twin.eq(cap) & t.comparison.eq(key)]
            np.testing.assert_allclose(
                s.set_index("fold").sort_index().test_logp,
                g.groupby("fold").logp.sum(),
                rtol=1.0e-9,
            )
        v = results("joint_power")
        self.assertEqual((len(v), v.replicates.min()), (56, 1024))
        check_rates(v)
        self.assertTrue((v.moving_observed >= v.linear_observed - 1.0e-10).all())
        a = results("joint_fit")
        self.assertEqual(len(a), len(joint.OUTCOMES) * len(joint.FRACTIONS))
        for key, g in a.groupby("comparison"):
            self.assertTrue(np.all(np.diff(g.sort_values("max_twin").log_likelihood) >= -1.0e-8))


if __name__ == "__main__":
    unittest.main()
