"""Independent checks on the membership calculation and delivered orbit results."""
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from scipy.stats import multivariate_t
from scipy.special import ndtr

from five_model import HD, ADDED, INPUT, OUT, HOST, derive
from assess import CONFIG, published
from bridge import Reference, shuffle, temperature, transition
from forecast_rv import get_draws
from migrations import classify
from mass_scale import cuts, expected, interval, membership
from ranking import TARGETS


class Gaussian:
    """A known, normalized target in the same parameter dimension as the fit."""

    hd = 72659
    k = 14
    nrv = 5
    n = 20
    count = 2
    binary = False
    angles = np.array([], int)
    center = np.linspace(-0.5, 0.5, n)

    def density(self, x):
        return -0.5 * (((x - self.center) ** 2).sum(1) + self.n * np.log(2.0 * np.pi))


class Numerical(unittest.TestCase):
    def test_reference(self):
        rng = np.random.default_rng(152)
        mix = (
            np.array([0.6, 0.4]),
            np.array([[0.0, -1.0], [1.0, 1.0]]),
            np.array([[[1.0, 0.0], [0.7, 0.73]], [[2.0, 0.0], [-1.0, 0.6]]]),
        )
        ref = Reference(mix)
        x = ref.draw(rng, 1024)
        known = sum(p * multivariate_t.pdf(x, m, L @ L.T, df=12.0) for p, m, L in zip(*mix))
        np.testing.assert_allclose(ref.log(x), np.log(known), rtol=5.0e-14)
        np.testing.assert_allclose(x.mean(0), mix[0] @ mix[1], atol=0.18)

    def test_schedule(self):
        ratio = np.zeros(8192) + 1.5
        beta, w, inc, ess = temperature(0.125, ratio)
        self.assertEqual(beta, 1.0)
        self.assertAlmostEqual(inc, 0.875 * 1.5)
        self.assertAlmostEqual(ess, len(ratio))
        ratio[12] += 80.0
        beta, w, inc, ess = temperature(0.125, ratio)
        self.assertLess(beta, 1.0)
        self.assertGreater(ess, 0.73 * len(ratio))
        self.assertAlmostEqual(w.max(), 0.003, places=7)
        with self.assertRaises(ValueError):
            temperature(0.0, np.array([0.0, np.inf]))

    def test_known_integral(self):
        rng = np.random.default_rng(12471)
        s = Gaussian()
        d = s.n
        ref = Reference((np.ones(1), np.zeros((1, d)), np.eye(d)[None]))
        x = ref.draw(rng, 6144)
        lp = s.density(x)
        lq = ref.log(x)
        beta = logz = 0.0
        for j in range(20):
            beta, w, inc, ess = temperature(beta, lp - lq)
            logz += inc
            idx = shuffle(w, rng)
            x, lp, lq = x[idx], lp[idx], lq[idx]
            rates = transition(s, np.zeros(d), ref, x, lp, lq, beta, 4, rng)
            self.assertTrue(((rates > 0.0) & (rates < 1.0)).all())
            np.testing.assert_allclose(s.density(x), lp)
            if beta == 1.0:
                break
            np.testing.assert_allclose(ref.log(x), lq)
        self.assertEqual(beta, 1.0)
        self.assertLess(abs(logz), 0.10)
        np.testing.assert_allclose(x.mean(0), s.center, atol=0.09)
        np.testing.assert_allclose(np.std(x, axis=0), 1.0, atol=0.07)

    def test_positive_truncation(self):
        self.assertAlmostEqual(interval(-1.0, np.inf, 0.0, 1.0), 1.0)
        self.assertAlmostEqual(interval(2.0, 4.0, 0.0, 1.0), 2.0 * (ndtr(4.0) - ndtr(2.0)))
        self.assertEqual(interval(2.0, 1.0, 0.9, 0.2), 0.0)
        self.assertGreater(interval(12.0, 13.0, 1.0, 1.0), 0.0)

    def test_critical_masses(self):
        for hd in HD + ADDED:
            tag = "gaps" if hd == 72659 else "joint"
            p = get_draws(INPUT / "draws", tag, hd)[0][::13]
            c = cuts(p)
            for m in [0.35, 0.6, 0.9, 1.2, 1.4, 1.8]:
                q = derive(p, np.full(len(p), m))
                for key, v in c.items():
                    z = q["mj" if key.startswith("m") else "au"]
                    np.testing.assert_array_equal(m >= v, z >= float(key[1:]))
                i, o = classify(q["mj"], q["au"])
                for actual, target in zip(membership(c, m, 1.0e-13, False), (i, o)):
                    np.testing.assert_array_equal(actual, target)

    def test_state_average(self):
        a = np.array([0.2, 0.4])
        case = (np.array([0.1, 0.5, 0.8]), np.array([1.0, 0.0, 0.0]), np.array([0.0, 0.5, 1.0]))
        b = expected(a, [case])
        self.assertAlmostEqual(b["mean_i"], 2.0 + 1.0 / 3.0)
        self.assertAlmostEqual(b["mean_o"], 0.5)
        self.assertAlmostEqual(b["no_outer"], 0.5)
        self.assertAlmostEqual(b["mean_diff"], 0.3 - (0.5 * 0.5 + 0.8) / 1.5)


def table(name):
    return pd.read_table(OUT / (name + ".tsv"))


class Archived(unittest.TestCase):
    def test_experiment_set(self):
        d = table("comparison")
        self.assertEqual(set(zip(d["mode"], d.hd)), set(CONFIG))
        self.assertEqual(len(d), len(CONFIG))
        q = d[d["mode"] == "joint"].set_index("hd")
        self.assertEqual(q.loc[list(HD), "visits"].sum(), 626)
        self.assertEqual(q.loc[list(ADDED), "visits"].sum(), 435)
        self.assertEqual(q.transits.sum(), 537)
        self.assertEqual(q.historical.sum(), 767)
        self.assertEqual(int(d.loc[d["mode"] == "gaps", "visits"].iloc[0]), 212)
        self.assertTrue((d.n == np.where(d.hd == 72659, 32768, 16384)).all())
        check = table("importance")
        self.assertEqual(len(check), 2 * len(CONFIG))
        self.assertTrue((check.n == np.where(check.hd.isin([72659, 204313]), 524288, 65536)).all())

    def test_repeated_annealing(self):
        d = table("bridge")
        self.assertEqual(len(d.groupby(["mode", "run"])), 8)
        for tag in ("joint", "gaps"):
            end = d[d["mode"] == tag].groupby("run").tail(1)
            self.assertTrue(((end.beta == 1.0) & (end.updates == 24)).all())
            self.assertTrue(((end.lineages > 100) & (end.unique > 7000)).all())
            self.assertTrue((end.particles == 8192).all())
            self.assertLess(end.in_both.max() - end.in_both.min(), 0.10)
            self.assertLess(end.log_int.max() - end.log_int.min(), 0.25)
            draws = get_draws(INPUT / "draws", tag, 72659)
            self.assertEqual(len(draws), 4)
            for j, p in enumerate(draws):
                last = end[end.run == j].iloc[0]
                self.assertAlmostEqual(last.e_p50, np.median(p[:, 1]), places=8)
                self.assertAlmostEqual(last.period_yr_p50, np.median(p[:, 0]) / 365.25, places=6)

    def test_period_priors(self):
        from assess import parameters, boxes

        for tag in ("joint", "gaps"):
            self.assertEqual(len(get_draws(INPUT / "direct", tag, 72659)), 2)
            p = np.vstack(get_draws(INPUT / "draws", tag, 72659))
            _, vals = parameters(72659, tag, p)
            ok = boxes(vals)
            d = table("sensitivity")
            a = d[(d.hd == 72659) & (d["mode"] == tag)].set_index("variant")
            self.assertAlmostEqual(a.loc["reference", "in_both"], ok.mean(), places=8)
            for cap in (120, 180, 240):
                used = vals["period_yr"] < cap
                row = a.loc["cap_" + str(cap) + "yr"]
                self.assertAlmostEqual(row.in_both, ok[used].mean(), places=8)
                self.assertLess(row.period_yr_p975, cap)

    def test_velocity_predictions(self):
        a = table("gaps_curve")
        b = table("gaps_prediction")
        self.assertEqual(len(a), 91)
        self.assertEqual(a.jd.nunique(), 91)
        g = table("gaps_grid")
        self.assertEqual(len(g), 161)
        self.assertTrue((np.diff(g.jd) > 0.0).all())
        self.assertTrue(((g.p025 <= g.p50) & (g.p50 <= g.p975)).all())
        for key in ("jd", "p025", "p50", "p975"):
            np.testing.assert_allclose(g[key].iloc[[0, -1]], a[key].iloc[[0, -1]], atol=1.0e-7)
        self.assertAlmostEqual(a.observed.mean(), 0.0, places=7)
        q = b[(b.test == "quartiles") & (b.extra == 2.0)].iloc[0]
        self.assertEqual((q.before, q.after), (22, 22))
        self.assertAlmostEqual(
            a.observed[-22:].mean() - a.observed[:22].mean(), q.observed, places=6
        )
        self.assertLess(q.p16, q.observed)
        self.assertGreater(q.p84, q.observed)
        self.assertEqual(
            b[b.test == "later"].after.unique().tolist(), [int((a.jd > q.last_original).sum())]
        )

    def test_binary_and_profiles(self):
        z = table("secondary_acceleration")
        self.assertTrue((z.along > 0.0).all())
        self.assertTrue((z.toward_sig > 3.0).all())
        self.assertAlmostEqual(
            z.iloc[0].along / z.iloc[0].along_error, z.iloc[0].toward_sig, places=6
        )
        p = table("profiles")

        def score(hd, mode, key):
            return p[(p.hd == hd) & (p["mode"] == mode) & (p.condition == key)].difference.item()

        self.assertLess(score(72659, "gaps", "catalogue_period_mass"), 2.0)
        self.assertLess(score(72659, "gaps", "GAPS_period_mass"), 2.0)
        self.assertLess(score(204313, "joint", "catalogue_period"), 2.0)
        self.assertGreater(score(204313, "joint", "catalogue_period_mass"), 10.0)
        d = table("comparison").query("hd==142").set_index("mode")
        self.assertLess(d.loc["joint", "inside"], 0.05)
        self.assertLess(d.loc["slow_binary", "inside"], 0.1)
        self.assertGreater(d.loc["no_binary", "inside"], 0.5)

    def test_entrants(self):
        v = table("handley_matches")
        self.assertEqual(len(v), 5)
        change = v[(v.old_mj < 10.0) & (v.new_mj >= 10.0) & (v.new_mj < 20.0)]
        self.assertEqual(set(change.host), {"HD169830", "HD183263"})
        self.assertEqual(change.stellar_cut.sum(), 1)
        d = table("visit_check")
        self.assertEqual(len(d), 36)
        for hd in ADDED:
            check = d[(d.hd == hd) & (d.run == -1)]
            self.assertEqual(len(check), 6)
            # A weak reweighting needs an independent direct fit at the same
            # cadence and width. Keep the original diagnostic, even if it fails.
            weak = check[check.ess / check.n <= 0.1]
            if hd == 169830:
                self.assertEqual(len(weak), 0)
            else:
                self.assertEqual(len(weak), 4)
                refit = table("visit_refit")
                self.assertEqual(len(refit), 8)
                # The largest RV residual at both cadences should match a
                # unique input row at the accuracy of the exported dates.
                velocities = pd.read_table(INPUT / "entry_velocities.tsv")
                residuals = table("fit").query("hd==183263").set_index("mode")
                for r in refit.itertuples():
                    self.assertAlmostEqual(r.jd, residuals.loc[r.mode, "rv_jd"], places=3)
                    valid = (
                        (velocities.hd == 183263)
                        & (velocities.tel == r.tel)
                        & (abs(velocities.jd - r.jd) < 0.00051)
                    )
                    self.assertEqual(int(valid.sum()), 1)
                    self.assertAlmostEqual(velocities[valid].rv.item(), r.rv, places=7)
                    self.assertAlmostEqual(velocities[valid].sigma.item(), r.sigma, places=7)
                for _, r in weak.iterrows():
                    alt = refit[
                        (refit.hd == hd) & (refit["mode"] == r["mode"]) & (refit.extra == r.extra)
                    ]
                    self.assertEqual(set(alt.run), {0, 1})
                    self.assertTrue((alt.ess / alt.n > 0.1).all())
                    self.assertTrue((alt.largest < 0.01).all())
                    self.assertTrue((alt["shape"] < 0.7).all())
                    self.assertLess(np.ptp(alt.mj_p50), 0.1)
                    self.assertLess(np.ptp(alt.in_bin), 0.02)
                    self.assertLess(np.ptp(alt.log_int), 0.1)
                    self.assertTrue((alt.visit_prob + alt.no_change <= 1.0 + 1.0e-9).all())
                    self.assertTrue((alt.lower_scale < alt.in_bin).all())
            self.assertLess(np.ptp(check.mj), 0.5)
            self.assertLess(np.ptp(check.e), 0.04)

    def test_classification(self):
        a = table("host_scale").query("scale=='reference'").set_index("hd").sort_index()
        b = table("assigned").set_index("hd").sort_index()
        np.testing.assert_array_equal(a.index, b.index)
        for key in ("inner", "outer", "both_inner", "both_outer"):
            np.testing.assert_allclose(a[key], b[key], atol=0.006)
        self.assertGreater(a.loc[183263, "outer"], 0.7)
        self.assertLess(a.loc[169830, "both_inner"], 0.5)
        self.assertGreater(a.loc[169830, "inner"], 0.95)
        self.assertTrue((a.both_outer <= a.outer + 1.0e-10).all())
        self.assertTrue((a.both_inner <= a.inner + 1.0e-10).all())
        self.assertTrue((a.inner + a.outer <= 1.0 + 1.0e-9).all())

    def test_analytic_contrast(self):
        a = table("host_contrast").query("scale=='reference'").set_index("rule")
        d = table("migration").query("omit==0").set_index("rule")
        self.assertEqual(set(a.index), set(d.index))
        for key in ("mean_i", "mean_o", "mean_diff"):
            np.testing.assert_allclose(
                a[key], d.loc[a.index, key], atol=0.009 if key != "mean_diff" else 0.003
            )
        q = table("handley_contrast").iloc[0]
        self.assertEqual((q.inner, q.outer), (8, 5))
        self.assertAlmostEqual(q.contrast, 0.21625)

    def test_omissions(self):
        i, o = published()
        for suffix in ("", "_nightly"):
            counts = table("migration_counts" + suffix)
            z = table("migration" + suffix)
            for rule, a in z.groupby("rule"):
                self.assertEqual(set(a.omit), {0, *o.index, *map(int, i.hd)})
                q = counts[counts.rule == rule]
                self.assertAlmostEqual(q.fraction.sum(), 1.0, places=8)
                self.assertEqual(q.draws.sum(), a.n.iloc[0])
                self.assertTrue(((a.positive >= 0.0) & (a.positive <= 1.0)).all())
                b = a[a.omit == 0].iloc[0]
                self.assertAlmostEqual(q.n_inner @ q.fraction, b.mean_i, places=6)
                self.assertAlmostEqual(q.n_outer @ q.fraction, b.mean_o, places=6)
                self.assertAlmostEqual(b.both_inner_mean - b.both_outer_mean, b.mean_diff, places=7)

    def test_priorities(self):
        d = table("priorities")
        self.assertEqual(len(d), 150)
        self.assertEqual(d.groupby(["years", "noise"]).ngroups, 15)
        for _, a in d.groupby(["years", "noise"]):
            self.assertEqual(set(a.hd), set(TARGETS))
            self.assertTrue(
                (a["rank_absolute"] == a.absolute.rank(ascending=False, method="min")).all()
            )
            np.testing.assert_allclose(a.start - a.after, a.absolute, atol=1.0e-8)
            np.testing.assert_allclose(a.absolute / a.start, a.gain, atol=1.0e-8)
        v = table("prediction_loss")
        self.assertTrue((v.expected_loss <= v.initial_loss + 1.0e-9).all())
        np.testing.assert_allclose(
            1.0 - v.expected_loss / v.initial_loss, v.fractional_gain, atol=1.0e-8
        )
        q = v[(v.quantity == "in_bin") & (v["mode"] == "gaps")]
        self.assertEqual(len(q), 3)
        np.testing.assert_allclose(q["mean"] * (1.0 - q["mean"]), q.initial_loss, atol=1.0e-8)


if __name__ == "__main__":
    unittest.main()
