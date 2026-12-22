import csv, io, unittest
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
from numpy import cos, sin, pi
from fetch_epochs import transits, match
import orbits as orb
import population as pop


class Check(unittest.TestCase):
    def test_ids(self):
        df = pd.DataFrame(
            dict(
                dr3_source_id=["123"],
                probable_match=["true"],
                source_id=["4623036865373793408"],
                parallax=[50],
            )
        )
        src = dict(dr3="123", dr4="")
        self.assertEqual(match(src, df)[0], "4623036865373793408")
        with self.assertRaises(ValueError):
            match(src, pd.concat([df, df]))
        with self.assertRaises(ValueError):
            match(dict(dr3="123", dr4="34"), df)

    def test_csv(self):
        f = io.StringIO()
        w = csv.writer(f)
        w.writerow(
            "source_id transit_id used_by_agis_al obs_time_tcb obs_time_bary_corr scan_pos_angle colour_factor_al centroid_pos_al centroid_pos_error_al parallax_factor_al".split()
        )
        w.writerow(
            [
                101,
                112,
                "[false, true, true]",
                "[0,1,2]",
                0,
                "[0,90,90]",
                "[1,0,0]",
                "[56,3,5]",
                "[.3,.3,.4]",
                0.5,
            ]
        )
        b = f.getvalue().encode()
        t = transits(b, "101", 45)
        self.assertAlmostEqual(t.east[0], 1)
        self.assertEqual(t.al_mas[0], 4)
        self.assertEqual(t.n_ccd[0], 2)
        self.assertAlmostEqual(t.err_mas[0], np.hypot(0.25, 0.1))
        with self.assertRaises(ValueError):
            transits(b, "100", 45)

    def test_population(self):
        for b in [0.0, 2.8, 5.3]:
            x, p = pop.sky(b)
            np.testing.assert_allclose(0.1 * p.sum(axis=1), 1, atol=1e-6)
        np.testing.assert_allclose(
            pop.curve(13, 4, 0, True), pop.curve(13, 4, 0, False)
        )
        d = pop.sample()
        d = d[d.source != "X"]
        self.assertEqual(
            (len(d), d.giant.sum(), d.multi.sum(), d.m_jup.count()), (28, 11, 8, 22)
        )
        self.assertEqual(len(pop.dai_sample(d)), 21)
        x = pd.read_csv("conditional.csv", index_col=0)
        self.assertTrue(x.index.is_monotonic_increasing)
        self.assertTrue((x.max() == 0).all())
        y = pd.read_csv("hierarchy.csv", index_col=0)
        self.assertLess(
            abs(y.loc["primary", "p_negative"] - y.loc["repeat", "p_negative"]), 0.01
        )
        self.assertLess(abs(y.loc["primary", "dlogZ"] - y.loc["repeat", "dlogZ"]), 0.03)

    def test_reject_catalogue_as_epochs(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "No full three-instrument"):
                pop.run(output=Path(tmp) / "no.csv", joint_only=True)

    def test_three_instruments(self):
        # Synthetic unit test only. Use a known seed and make catalogue
        # inclination deliberately inconsistent with the injected inclination.
        rng = np.random.default_rng(92)
        name = "HD50554"
        row = dict(host=name, hip="", period_min_d="5.969362", dr4="12345")
        P, e, K, M, w, inc, node, px = 1223.0, 0.36, 230.0, 1.0, 1.5, 1.0, 2.0, 80.0
        t = np.sort(rng.uniform(2450000, 2460000, 180))
        t0 = np.median(t)
        x, y, D = orb.xy(t - t0, P, e, M)
        v = K * ((x / D + e) * cos(w) - y / D * sin(w)) + 43.0
        with tempfile.TemporaryDirectory() as path:
            root = Path(path)
            folder = root / name
            folder.mkdir()
            np.savetxt(
                folder / (name + "_test.dat"),
                np.c_[t, v, np.ones(len(t))],
                header="BJD RV err",
            )
            (folder / (name + "_hipgaia.hg123")).write_text("header\n0 0 0 0 0 80\n")
            for gaia in [True, False]:
                tt = np.sort(rng.uniform(0, 2000, 80)) + (2457000 if gaia else 2447500)
                a = rng.uniform(-pi, pi, len(tt))
                l, m = sin(a), cos(a)
                pf = rng.normal(size=len(tt))
                x, y, _ = orb.xy(tt - t0, P, e, M)
                A = K * P * np.sqrt(1 - e * e) * px / (2 * pi * 1731456.8368 * sin(inc))
                z = A * (
                    (x * cos(w) - y * sin(w)) * (l * sin(node) + m * cos(node))
                    + (x * sin(w) + y * cos(w))
                    * cos(inc)
                    * (l * cos(node) - m * sin(node))
                )
                dt = (tt - tt.mean()) / 365.25
                obs = z + l * (5 + dt) + m * (1 + 2 * dt) + pf * px
                if gaia:
                    pd.DataFrame(
                        dict(
                            source_id="12345",
                            transit_id=range(len(tt)),
                            jd_tdb=tt,
                            east=l,
                            north=m,
                            pf=pf,
                            colour=rng.normal(size=len(tt)),
                            al_mas=obs,
                            err_mas=0.05,
                            parallax_mas=px,
                        )
                    ).to_csv(root / "12345.csv", index=False)
                else:
                    np.savetxt(
                        folder / (name + "_hip2.abs"),
                        np.c_[tt, tt, dt, pf, l, m, obs, np.ones(len(tt))],
                        header="BJD orbit dt pf l m y err",
                    )
            r = orb.fit(root, row, root)
            self.assertEqual((r["summary"], r["ngaia"], r["nhip"]), (0, 80, 80))
            self.assertAlmostEqual(r["P_days"], P, delta=0.2)
            self.assertAlmostEqual(r["i50"], np.degrees(inc), delta=1.0)
            self.assertAlmostEqual(r["e"], e, delta=0.002)
