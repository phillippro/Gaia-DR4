"""Offline regression tests. Synthetic data are restricted to unit tests."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

import audit_release as audit
from catalogue import (DEFAULT_ARCHIVE, HERE, gold_audit, mass_bin, nss_stability,
                       raw, select, transitions, window)
from estimates import hc3
from predict import BETA, MIX, bootstrap_scores, density, evaluate, fit, shapes
from sensitivity import DEFAULT_PILOT, load_pilot, project


def reference(name):
    return pd.read_csv(HERE/"results"/(name + ".tsv"), sep="\t")


class Snapshot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d, cls.g = raw(DEFAULT_ARCHIVE)
        cls.s = select(cls.d, cls.g)
        cls.z = cls.s[cls.s.flag_bits.eq(0)].reset_index(drop=True)
        cls.t = load_pilot(DEFAULT_PILOT)

    def test_boundaries(self):
        self.assertEqual(list(mass_bin(np.array([.79, .8, 4, 10, 23]))),
                         ["outside", "0.8-4", "4-10", "10-23", "outside"])
        self.assertEqual(list(window(pd.Series([.075, .325, .381, .405, .655, .7, np.nan]))),
                         ["low", "low", "other", "high", "high", "other", "missing"])

    def test_ids_and_baseline(self):
        self.assertEqual(self.d.o_e.count(), 89542)
        self.assertEqual(self.z.groupby("mass_bin").size().to_dict(), {"0.8-4": 96, "4-10": 368, "10-23": 174})
        self.assertEqual(self.s.bit4.sum(), 927)
        self.assertEqual(self.z.common_domain.sum(), 421)
        legacy = pd.read_csv(HERE.parent / "recovery/results/hosts.tsv", sep="\t")
        sub = self.z[self.z.mass_mj.ge(5) & self.z.mass_mj.lt(20)]
        self.assertEqual(set(legacy.source_id[legacy["flags"] == 0]), set(sub.source_id))
        self.assertTrue((self.z.source_id > 2**53).any())
        self.assertEqual(list(self.z.sky.unique()), list(range(12)))

    def test_gold_ids(self):
        audit_tables = gold_audit(self.d, self.g, self.s)
        w, ex = audit_tables["gold_audit"], audit_tables["table8_audit"]
        self.assertEqual(list(w[["in_union", "oo_in_extract", "screened", "included"]].sum()),
                         [1024, 877, 311, 298])
        self.assertEqual(w.loc[w.included & (w.gold_bin != w.oo_bin)].shape[0], 21)
        self.assertEqual(set(ex.source_id[ex.oo_in_extract]),
                         {180905465620289024, 231618931920424704, 235907645740491904})
        self.assertEqual(ex.loc[ex.source_id.eq(193705911271296384), "paper_type"].item(), "S")
        self.assertLess(ex.loc[ex.source_id.eq(193705911271296384), "paper_mode_e"].item(), .405)

    def test_stability(self):
        t = nss_stability(self.z)["nss_stability"]
        mid = t[(t["sample"] == "unflagged") & (t.mass == "4-10")].iloc[0]
        self.assertEqual([mid.n, mid.changed, mid.flipped, mid.diff_gt_01], [244, 67, 11, 43])
        c = transitions(self.z)
        self.assertEqual([len(c), c.pair.sum(), c.nss_same_sides.sum()], [31, 19, 15])
        self.assertFalse((c.mass_above == c.ratio_above).any())

    def test_analytic_bands(self):
        mid = self.z[self.z.mass_mj.between(4, 10, inclusive="left")]
        a = np.cbrt((mid.days/365.25)**2 * (mid.host_msun + mid.mass_mj/1047.35))
        u = np.log10(a/(2.7*mid.host_msun))
        groups = [mid.e[(u >= left) & (u < left+.15)] for left in [-.225, -.075, .075]]
        self.assertEqual([len(x) for x in groups], [63, 222, 65])
        delta = groups[1].mean() - .5*(groups[0].mean() + groups[2].mean())
        self.assertAlmostEqual(delta, -.000427870814020459)
        self.assertEqual(mid.period.eq("centre").sum(), 219)

    def test_regression_against_delete_one(self):
        x = self.z[self.z.mass_bin == "4-10"]
        X = np.column_stack([np.ones(len(x)), np.log2(x.mass_mj/6), np.log(x.distance_pc/100),
                             np.log(x.host_msun/.8), np.log(x.days/1000)])
        y = x.e.values
        b, V = hc3(X, y)
        # HC3 equals the sum of outer products of the case-deletion shifts around the full fit.
        shifts = []
        for i in range(len(x)):
            ok = np.arange(len(x)) != i
            shifts.append(np.linalg.lstsq(X[ok], y[ok], rcond=None)[0]-b)
        np.testing.assert_allclose(V, np.asarray(shifts).T @ shifts, atol=1e-13)
        self.assertAlmostEqual(b[1], .102593601676353)
        q = X.copy()
        q[:, 1] = np.log2(x.q/.007)
        bq, _ = hc3(q, y)
        np.testing.assert_allclose(q@bq, X@b, atol=1e-12)
        with self.assertRaises(ValueError):
            hc3(np.column_stack([X, X[:, 0]]), y)

    def test_held_out_does_not_change_fit(self):
        x = self.z[self.z.mass_bin.eq("4-10")]
        train, test = x[x.in_gold], x[~x.in_gold]
        with self.assertRaises(ValueError):
            evaluate(train, train)
        p, score, diff = evaluate(train, test)
        other, _, _ = evaluate(train, test.assign(e=.75))
        for name in [BETA, MIX]:
            np.testing.assert_allclose(p[name], other[name], atol=1e-12)
        self.assertAlmostEqual(diff, 4.00389858, places=4)
        self.assertAlmostEqual((score[MIX]-score[BETA]).sum(), -1.04856899, places=4)
        scored = reference("held_out")
        for key in ("4-10", "4-10_outside_sky"):
            ids = scored.loc[scored.comparison == key, "source_id"]
            self.assertTrue(ids.is_unique)
            self.assertEqual(set(ids), set(test.source_id))
        curves = shapes({"density_parameters": reference("density_parameters")}, self.z)
        self.assertEqual(list(curves["modes"].model), [BETA, MIX])
        self.assertEqual(curves["test_histogram"].n.sum(), 178)

    def test_refit_replay(self):
        b = bootstrap_scores(self.z, 4)
        np.testing.assert_allclose(b, reference("refits").head(4), rtol=3e-5, atol=3e-5)

    def test_native_trial_decisions(self):
        x = self.t[self.t.days.between(300, 3000) & self.t.mass_mj.ge(4) & self.t.mass_mj.lt(10)]
        self.assertEqual(len(x), 3776)
        for w, counts in [("low", [1060, 83, 57]), ("high", [1022, 54, 33])]:
            a = x[x.window.eq(w)]
            self.assertEqual([len(a), a.empirical_det.sum(), a.empirical_p5.sum()], counts)
        self.assertTrue((self.t.empirical_hit.gt(0) & self.t.empirical_det.eq(0)).any())
        self.assertTrue((self.t.empirical_p1 <= self.t.empirical_p5).all())
        self.assertTrue((self.t.empirical_p5 <= self.t.empirical_det).all())
        self.assertEqual(self.t.region.eq("02312").sum(), 468)
        self.assertEqual(self.t.region.eq("A03021").sum(), 23)
        direct = x[x.window.isin(["low", "high"])].pivot_table(
            values="empirical_p5", index="source_id", columns="window", aggfunc="mean").dropna()
        self.assertEqual(len(direct), 310)
        self.assertAlmostEqual((direct.low-direct.high).mean(), .0296543778801843)
        scen = project(self.t)
        r = scen[(scen.population == "beta_2_3") & (scen.mass == "4-10") & (scen.stage == "empirical_p5")]
        self.assertEqual([r.draws.item(), r.hosts.item()], [152, 48])
        self.assertAlmostEqual(r.true_mean_e.item(), .3205, places=4)


class Densities(unittest.TestCase):
    def test_normalization_and_gradients(self):
        grid = (np.arange(100000)+.5)/100000
        e = np.array([.002, .29, .72, .97])
        x = np.array([-1., -.4, .3, 1.3])
        for family, p in [(BETA, np.array([.3, .9, -.2, .5])),
                          (MIX, np.array([.33, .56, .21, -.7, 1.1]))]:
            for xx in [-.5, 0, .5]:
                self.assertAlmostEqual(np.exp(density(grid, xx, p, family)).mean(), 1., places=7)
            logp, grad = density(e, x, p, family, gradient=True)
            np.testing.assert_array_equal(logp, density(e, x, p, family))
            for j, delta in enumerate(np.eye(len(p))*1e-6):
                num = (density(e, x, p+delta, family)-density(e, x, p-delta, family))/2e-6
                np.testing.assert_allclose(grad[j], num, rtol=2e-6, atol=1e-7)
        with self.assertRaises(ValueError):
            fit(np.arange(6)/10, np.zeros(6), BETA)


@unittest.skipUnless(importlib.util.find_spec("astropy"), "Optional FITS reader needs Astropy")
class ReleaseReader(unittest.TestCase):
    def make_file(self, path, ids):
        from astropy.io import fits
        columns = []
        for k in audit.FIELDS:
            data = np.asarray(ids) if k == "source_id" else np.arange(len(ids))
            fmt = "K" if k in ["source_id", "flag_bits"] else "D"
            columns.append(fits.Column(name=k, format=fmt, array=data))
        fits.BinTableHDU.from_columns(columns).writeto(path)

    def test_chunk_boundaries_and_checksum(self):
        base = 193705911271296384
        ids = np.array([base+i for i in (1, 3, 4, 6, 7, 9, 10, 13)], dtype=np.int64)
        with tempfile.TemporaryDirectory() as out:
            path = Path(out)/"test.fits"
            self.make_file(path, ids)
            targets = np.array([base+i for i in (0, 1, 3, 5, 6, 7, 8, 13, 14)], dtype=np.int64)
            rows, info = audit.read_targets(path, targets, block=2)
            self.assertEqual(list(rows.index), list(ids[[0, 1, 3, 4, 7]]))
            self.assertEqual(list(rows.flag_bits), [0, 1, 3, 4, 7])
            self.assertEqual([info["rows"], info["zero_flags"]], [8, 1])
            with self.assertRaises(ValueError):
                audit.verify_release(path)
            with self.assertRaises(ValueError):
                audit.read_targets(path, targets.astype(float))
            bad = Path(out)/"bad.fits"
            ids[2] = ids[1]
            self.make_file(bad, ids)
            with self.assertRaises(ValueError):
                audit.read_targets(bad, targets, block=2)

    def test_release_comparison(self):
        ids = pd.Index([200021510356693120, 231618931920424704, 235907645740491904], name="source_id")
        g = pd.DataFrame(index=ids[1:])
        d = pd.DataFrame(dict(o_P=[1200., 700.], o_e=[.4, .2], o_flag_bits=[0., 4.]), index=ids[:2])
        s = pd.DataFrame(dict(source_id=ids[:1], flag_bits=[0]))
        y = pd.DataFrame(dict(period_days=[1200., 700., 800.], eccentricity=[.4, .2, .3],
                              flag_bits=[0, 4, 0]), index=ids)
        out, counts = audit.compare(d, g, s, y)
        self.assertEqual(counts["extra_gold"], 1)
        self.assertEqual(list(out.source_id), list(ids))
        y.loc[ids[1], "eccentricity"] += .1
        with self.assertRaises(AssertionError):
            audit.compare(d, g, s, y)


if __name__ == "__main__":
    unittest.main()
