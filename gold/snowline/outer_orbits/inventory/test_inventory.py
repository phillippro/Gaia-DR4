"""Check the additional joint orbits against independent calculations and public data."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from five_model import (
    HD,
    ADDED,
    NIGHTLY,
    night_id,
    bin_nights,
    HOST,
    INPUT,
    OUT,
    TAU,
    System,
    stellar_pair,
    binary_shifts,
    JREF,
    DAYS,
    AU,
    GM_SUN,
    elements,
    EPOCH,
    data,
    derive,
    HERE,
)
from build import compile_system
from secondary import integrate
from search import center_on
from pilots import nearby, choose_blocks
from visit_check import influence, likelihood_ratio
from migrations import classify


class Inputs(unittest.TestCase):
    def test_inventory(self):
        h = data("stars")
        self.assertEqual(h.hd.to_list(), list(HD))
        self.assertEqual(h.gaia.to_list(), [135, 69, 70, 66, 55])
        self.assertEqual(h.hip_scans.to_list(), [198, 112, 82, 112, 80])
        self.assertLess(h.offset_arcsec.max(), 0.01)
        t = pd.read_table(HERE.parents[1] / "selection/results/cui_orbits.tsv")
        q = t[
            t.mass.between(10.0, 20.0, inclusive="left") & t.au.between(5.0, 20.0, inclusive="left")
        ]
        self.assertEqual(sorted(q.source_id), sorted(h.gaia_source_id))
        self.assertEqual(sorted(q.hip_id), sorted(h.hip_id))
        self.assertEqual(h.gaia_source_id.dtype.kind, "i")
        self.assertEqual(h.hip_id.nunique(), 5)
        self.assertEqual(len(data("hip")), 584)
        self.assertEqual(len(data("gaia")), 395)
        self.assertTrue(data("gaia").transit_id.is_unique)

    def test_velocities(self):
        r = data("velocities")
        self.assertEqual(len(r), 626)
        self.assertTrue(r.jd.between(2449900.0, 2460000.0).all())
        self.assertFalse(r.duplicated(["hd", "tel", "jd"]).any())
        self.assertTrue(r.sigma.gt(0.0).all())
        self.assertEqual(r.groupby("hd").size().tolist(), [131, 78, 121, 83, 213])
        a = data("harps_n")
        self.assertEqual(len(a), 91)
        self.assertEqual(a.jd.nunique(), 91)
        self.assertTrue(a.jd.between(2456295.0, 2460047.0).all())
        self.assertEqual(a.sigma.median(), 0.62)
        self.assertFalse(a.jd.between(2459656.0, 2459658.0).any())
        self.assertTrue(set(a.tel).isdisjoint(r.tel))
        self.assertTrue((a.jd > r.query("hd==72659").jd.max()).any())

    def test_entry_sources(self):
        r = data("entry_stars")
        self.assertEqual(r.hd.tolist(), list(ADDED))
        self.assertLess(r.offset_arcsec.max(), 0.002)
        self.assertEqual(r.gaia.to_list(), [47, 95])
        self.assertEqual(r.hip_scans.to_list(), [89, 94])
        self.assertTrue(r.logg_c.gt(3.9).all())
        q = data("entry_gaia")
        self.assertTrue(q.transit_id.is_unique)
        self.assertEqual(len(q), 142)
        self.assertEqual(len(data("entry_hip")), 183)
        self.assertTrue(set(q.transit_id).isdisjoint(data("gaia").transit_id))
        self.assertEqual(r.gaia_source_id.dtype.kind, "i")
        z = pd.read_table(HERE.parents[1] / "selection/results/cui_orbits.tsv")
        a = z[z.hd.isin(ADDED)].sort_values("hd")
        self.assertTrue(a.mass.lt(10.0).all())
        self.assertEqual(a.source_id.to_list(), r.gaia_source_id.to_list())
        self.assertEqual(a.hip_id.to_list(), r.hip_id.to_list())
        sample = data("entry_velocities")
        duplicates = data("entry_duplicates")
        self.assertEqual(len(duplicates), 7)
        self.assertEqual(len(duplicates.merge(sample)), 7)
        self.assertTrue(duplicates.tel.eq("apf").all())
        self.assertFalse(sample.duplicated(["hd", "jd", "tel"]).any())
        self.assertEqual(sample.groupby("hd").size().tolist(), [85, 350])
        self.assertEqual(r.visits.sum(), len(sample) + len(duplicates))

    def test_night_grouping(self):
        ref = pd.concat([data("velocities"), data("entry_velocities"), data("harps_n")])
        a = bin_nights(ref)
        self.assertEqual(
            set(NIGHTLY),
            set(
                ref.hd.unique()[
                    np.array(
                        [len(a[a.hd == h]) < 0.9 * len(ref[ref.hd == h]) for h in ref.hd.unique()]
                    )
                ]
            ),
        )
        for h, n in zip(NIGHTLY, (91, 57, 61, 295)):
            self.assertEqual(len(a[a.hd == h]), n)
        self.assertEqual(a[a.hd == 183263].night.nunique(), 290)
        self.assertFalse(a.duplicated(["hd", "night", "tel"]).any())
        np.testing.assert_array_equal(night_id(a), a.night)
        self.assertTrue(a.sigma.gt(0.0).all())
        row = a.loc[a.sigma.idxmin()]
        mask = (ref.hd == row.hd) & (ref.tel == row.tel) & (night_id(ref) == row.night)
        self.assertAlmostEqual(row.rv, ref.rv[mask].mean())
        self.assertAlmostEqual(row.sigma, np.linalg.norm(ref.sigma[mask]) / mask.sum())

    def test_mass_axis_cuts(self):
        m = np.array([10.0, 10.0, 20.0, 19.0, 15.0, 9.0, 15.0])
        a = np.array([2.0, 5.0, 5.0, 20.0, 1.0, 6.0, 19.99])
        i, o = classify(m, a)
        np.testing.assert_array_equal(i, [1, 0, 0, 0, 0, 0, 0])
        np.testing.assert_array_equal(o, [0, 1, 0, 0, 0, 0, 1])

    def test_secondary(self):
        b = data("binary")
        self.assertEqual(b.source_id.iloc[0], data("stars").gaia_source_id.iloc[0])
        self.assertEqual(b.source_id.iloc[1], data("secondary_star").source_id.iloc[0])
        self.assertLess(abs(np.diff(b.parallax)[0]), 0.01)
        self.assertEqual(len(data("secondary_gaia")), 104)
        self.assertTrue(data("secondary_gaia").transit_id.is_unique)
        self.assertGreater(
            len(set(data("secondary_gaia").transit_id) - set(data("gaia").transit_id)), 90
        )


class Fit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.lib = compile_system(cls.tmp.name)
        cls.solutions = json.loads((INPUT / "modes5.json").read_text())
        cls.solutions.extend(json.loads((INPUT / "modes_entry.json").read_text()))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_agreement(self):
        for hd in HD + ADDED:
            for kw in [{}, {"mode": "gaia"}, {"null": True} if hd != 62364 else {"field": False}]:
                s = System(hd, self.lib, **kw)
                p = s.decode(s.start[None])[0][0]
                ref, _ = s.independent(p)
                np.testing.assert_allclose(s.evaluate(p[None])[0], ref, atol=1.0e-5, rtol=2.0e-6)
            s = System(hd, self.lib)
            x = np.array([rec["x"] for rec in self.solutions if rec["hd"] == hd])
            p = s.decode(x)[0]
            fits = s.evaluate(p)
            for k, v in enumerate(p):
                b, _ = s.independent(v)
                np.testing.assert_allclose(b, fits[k], rtol=3.0e-5, atol=4.0e-5)
            np.testing.assert_allclose(
                s.density(x),
                [rec["l"] for rec in self.solutions if rec["hd"] == hd],
                rtol=1.0e-6,
                atol=0.001,
            )

    def test_marginal_rv_increments(self):
        for hd in ADDED:
            r = max([v for v in self.solutions if v["hd"] == hd], key=lambda v: v["l"])
            p = np.array(r["p"])[None, :]
            for nightly in (False, True):
                s = System(hd, self.lib, nightly=nightly)
                a, b = influence(s, p)
                q = likelihood_ratio(a, b, 15.0)
                orig = s.evaluate(p)[0, 0]
                for j in (0, int(np.argmax(q)), len(s.rv) - 1):
                    v = s.rv[j, 2]
                    s.rv[j, 2] = v + 15.0 ** 2
                    diff = s.evaluate(p)[0, 0] - orig
                    self.assertAlmostEqual(diff, q[0, j], places=7)
                    s.rv[j, 2] = v

    def test_two_visit_ratios(self):
        # Independent oracle. Inflate each measurement in turn and solve the
        # joint likelihood again, then marginalize over the affected index.
        from scipy.special import logsumexp
        from visit_refit import VisitModel, WIDTHS

        for tag in ("joint", "nightly"):
            s = VisitModel(self.lib, tag)
            path = INPUT / "chains" / f"{tag}_183263_0.npz"
            with np.load(path) as z:
                x = np.vstack([z["start"], z["chain"][-1, :2, :-1]])
            p, prior = s.decode(x)
            f = s.evaluate(p)
            ratios = s.ratios(p, f)
            for col, w in enumerate(WIDTHS):
                ll = []
                for j in range(len(s.rv)):
                    saved = s.rv[j, 2]
                    try:
                        s.rv[j, 2] = saved + w ** 2
                        ll.append(s.evaluate(p)[:, 0] - f[:, 0])
                    finally:
                        s.rv[j, 2] = saved
                observed = np.logaddexp(0.0, logsumexp(ll, axis=0) - np.log(len(ll))) - np.log(2.0)
                np.testing.assert_allclose(ratios[:, col], observed, rtol=1.0e-8, atol=1.0e-8)
            expected = prior + f[:, :2].sum(1) + logsumexp(ratios, axis=1) - np.log(2.0)
            np.testing.assert_allclose(s.density(x), expected, atol=1.0e-8, rtol=1.0e-10)

    def test_five_instruments(self):
        s = System(72659, self.lib, gaps=True)
        self.assertEqual(len(s.rv), 212)
        self.assertEqual(s.nrv, 5)
        x = np.repeat(s.start[None, :], 3, axis=0)
        x[:, -1] = np.log([0.6, 2.0, 15.0])
        p = s.decode(x)[0]
        f = s.evaluate(p)
        self.assertGreater(np.ptp(f[:, 0]), 10.0)
        self.assertEqual(np.ptp(f[:, 1]), 0.0)
        for v, a in zip(p, f):
            np.testing.assert_allclose(a, s.independent(v)[0], atol=3.0e-5, rtol=5.0e-6)

    def test_prior(self):
        for hd in HD + ADDED:
            s = System(hd, self.lib)
            x = s.start.copy()
            x[:7] = elements(np.mean(s.bounds[0]), 0.4, 57.0, EPOCH - 32.0, 45.0, 30.0, 188.0)
            p, pri = s.decode(x[None])
            np.testing.assert_allclose(
                p[0, 1:6], [0.4, np.deg2rad(57.0), EPOCH - 32.0, 45.0, np.cos(np.pi / 6.0)]
            )
            expected = np.log1p(-p[0, 5 : s.k : 7] ** 2).sum()
            self.assertAlmostEqual(expected, pri[0])
            z = x.copy()
            z[s.angles] += TAU * 3
            center_on(z[None], x, s.angles)
            np.testing.assert_allclose(z, x, atol=1.0e-13)
            x[1] = 1.0
            self.assertTrue(np.isneginf(s.density(x[None])[0]))
            x = s.start.copy()
            x[s.k] = np.log(0.0001)
            self.assertTrue(np.isneginf(s.density(x[None])[0]))

    def test_proposals(self):
        for hd in [142, 156279, 72659]:
            s = System(hd, self.lib)
            rec = max([r for r in self.solutions if r["hd"] == hd], key=lambda r: r["l"])
            L = nearby(s, np.array(rec["x"]))
            self.assertGreater(np.linalg.eigvalsh(L @ L.T).min(), 0.0)
            m = choose_blocks(s, np.linspace(0.0, 1.0, 20))
            self.assertEqual(m.shape, (20, s.n))
            self.assertTrue(m.any(1).all())
            self.assertTrue(m.all(1).any())


class Motion(unittest.TestCase):
    def test_binary(self):
        x, gm, f = stellar_pair(33)
        r = np.linalg.norm(x[:, :3], axis=1)
        self.assertAlmostEqual(gm * f, 0.59 * GM_SUN * (DAYS * 86400.0) ** 2 / AU ** 3)
        self.assertTrue(100.0 < r.min() < 102.0)
        self.assertAlmostEqual(r[0], r[-1])
        self.assertAlmostEqual(2.0 * gm / r[-1], np.sum(x[-1, 3:] ** 2))
        h = 0.02
        rv = np.zeros((2, 6))
        rv[:, 0] = JREF + np.array([-h, h]) * DAYS
        sky = np.zeros((4, 9))
        sky[:, 0] = np.tile(rv[:, 0], 2)
        sky[:2, 3] = 1.0
        sky[2:, 5] = 1.0
        z, t = binary_shifts(rv, sky, np.empty((0, 5)), 33)
        acceleration = x[:, :3] * gm * f / r[:, None] ** 3
        predicted = np.column_stack(
            (
                (t[:, 2] + t[:, 3]) / h ** 2,
                (t[:, 4] + t[:, 5]) / h ** 2,
                (t[:, 1] - t[:, 0]) / (2 * h) * 86400.0 * DAYS / AU,
            )
        )
        np.testing.assert_allclose(predicted, acceleration, rtol=0.0001, atol=4.0e-9)
        np.testing.assert_allclose(z, x[:, 2])

    def test_conditional_covariance(self):
        rng = np.random.default_rng(57)
        y = rng.normal(size=81)
        A = rng.normal(size=(81, 6))
        noise = rng.uniform(0.03, 0.2, 81)
        l, b, c, j = integrate(y, A, noise, 41)
        self.assertGreater(j, 0.001)
        self.assertLess(j, 1.0)
        self.assertGreater(np.linalg.eigvalsh(c).min(), 0.0)
        # Adding a component lying within the flat prior subspace changes only beta.
        q, b1, c1, j1 = integrate(y + 5.5 * A[:, 1], A, noise, 41)
        self.assertAlmostEqual(l, q, places=8)
        self.assertAlmostEqual(j, j1, places=8)
        self.assertAlmostEqual(b1[1] - b[1], 5.5, places=8)
        np.testing.assert_allclose(c, c1, atol=1.0e-11)


if __name__ == "__main__":
    unittest.main()
