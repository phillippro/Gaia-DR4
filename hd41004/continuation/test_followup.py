"""Offline follow-up tests. Numerical tests also run without the local mirrors."""
import json
import csv
import contextlib
import io
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.stats import norm

import binary as b
import cadence
import discriminate
import epoch_audit as audit
import holdouts as ho
import pairs
import rv_design as rv
import gaia_windows as windows
import sky_plan
import gaia_check
import hgca
import hgca_blend
import hgca_joint
import motion_stress
import hip_joint
import hip_scan
import interactions as dyn
import speckle as sp
import table2


HERE = Path(__file__).resolve().parent
DATA = Path(os.getenv("HD41004_DATA", b.DEFAULT))
BASE = Path(os.getenv("HD41004_OUT", HERE / "results"))
OUT = Path(os.getenv("HD41004_FOLLOWUP", HERE / "followup"))
HIP = Path(os.getenv("HD41004_HIP", DATA.parent / "hip1" / "hip1.csv"))
IMAGING = Path(
    os.getenv(
        "HD41004_IMAGING",
        DATA.parents[2] / "imaging" if len(DATA.parents) > 2 else HERE / "imaging",
    )
)
HGCA = Path(os.getenv("HD41004_HGCA", DATA.parent.parent / hgca.NAME))
DR3 = Path(os.getenv("HD41004_DR3", DATA.parent.parent.parent / "periodogram/data/nasa"))
OBSERVED = all((DATA / f).exists() for f in b.FILES)


def records(table):
    return sp.read_fits(OUT / (table + ".tsv"))


class NumericalTests(unittest.TestCase):
    def test_ephemeris_from_printed_elements(self):
        rho, pa = audit.tokovinin(np.array([2018.0, 2019.0]))
        np.testing.assert_allclose(rho, [268.0, 258.0], atol=1.1, rtol=0)
        np.testing.assert_allclose(pa, [156.3, 154.6], atol=0.15, rtol=0)

    def test_keplerian_phase_convention(self):
        jd = np.array([b.REF_A - 10.0, b.REF_A, b.REF_A + 9650.0])
        x = np.array([963.0, 0.87, 0.11, 2.8, 59.0])
        p, e, phase, om, k = x
        v = b.inner(jd, [p, e, -phase * b.TAU, om, k], b.REF_A)[2]
        np.testing.assert_allclose(rv.forecast_rv(x[None, :], jd)[0], v, atol=1e-9)

    def test_contrast_noise_and_drift(self):
        jd = b.EPOCH + np.array([0.0, 11.0, 29.0, 38.0])
        ix = np.array([[0, 1, 2], [0, 2, 3]])
        v = 310 + 2.13 * (jd - b.EPOCH)
        c, s = rv.curvature(jd, v, ix)
        np.testing.assert_allclose(c, 0, atol=1e-10)
        w = 11 / 29
        self.assertAlmostEqual(s[0] ** 2, 1 + w * w + (1 - w) ** 2)
        np.testing.assert_allclose(rv.power(jd, v[None, :], ix), 2 * norm.sf(3), atol=1e-12)
        W = cadence.project(jd, 2)
        np.testing.assert_allclose(W.T @ W, np.eye(1), atol=1e-13)
        np.testing.assert_allclose((v + (jd - b.EPOCH) ** 2) @ W, 0, atol=1e-10)
        with self.assertRaises(ValueError):
            cadence.project(jd[:3], 2)

    def test_simple_gaussian_classifier(self):
        # For N(0,1) versus N(2,1) the optimal equal-prior success rate is Phi(1).
        jd = np.arange(3, dtype=float) + b.EPOCH
        a = np.zeros((4, 3))
        d = a.copy()
        d[:, 1] = 2 * np.sqrt(1.5) * rv.SIGMA
        ix = np.array([[0, 1, 2]])
        mass = discriminate.density(discriminate.means(jd, d, ix))
        self.assertAlmostEqual(mass.sum(), 1.0, places=12)
        result = discriminate.classify(jd, (a, d), (a, d), ix)
        self.assertAlmostEqual(np.mean(result), norm.cdf(1), delta=0.0002)

    def test_nightly_split_and_matching(self):
        t = np.array([1.0, 1.1, 2.0, 2.1, 3.0, 3.1])
        group = np.floor(t)
        y = group ** 2
        pred = pairs.predict_by_night(np.ones((len(y), 1)), y, group)
        np.testing.assert_allclose(pred, [6.5, 6.5, 5, 5, 2.5, 2.5])
        np.testing.assert_array_equal(pairs.subtract_groups(y, group), 0)
        ix, offset = pairs.match(t, t[::-1] + 0.0001)
        np.testing.assert_allclose(offset, 8.64, rtol=1e-9)
        np.testing.assert_array_equal(ix, np.arange(6)[::-1])
        with self.assertRaises(ValueError):
            pairs.match(t, np.r_[t, t[0]])
        with self.assertRaises(ValueError):
            pairs.match(t, t[:-1])

    def test_mock_vizier_safety(self):
        # Synthetic I/O fixture only. No archive rows or fitted signals.
        text = "# comment\nrecno\tRVB\tJD\tRVA\n\tkm/s\td\tkm/s\n--\t--\t--\t--\n"
        text += "".join(f"{i+1}\t45.100\t{2452300+i}\t42.100\n" for i in reversed(range(149)))
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "fixture.tsv"
            f.write_text(text)
            jd, va, vb = table2.read_vizier(f)
            self.assertEqual(len(jd), 149)
            np.testing.assert_allclose(va, 42100.0)
            np.testing.assert_allclose(vb, 45100.0)
            old = ((jd, va), (jd[:103], vb[:103]), None)
            data, report = table2.align(old, (jd, va, vb))
            self.assertEqual((len(data[1][0]), report["new_B_epochs"]), (149, 46))
            with self.assertRaises(ValueError):
                table2.align(old, (jd, va + 5, vb))
            for corrupted in (
                text.replace("km/s", "m/s"),
                text.replace("45.100", "", 1),
                text.replace("2452300", "2452301"),
                text[:-20],
            ):
                f.write_text(corrupted)
                with self.assertRaises(ValueError):
                    table2.read_vizier(f)


class SavedChecks(unittest.TestCase):
    def test_cartesian_initial_conditions(self):
        cases = dict(dyn.cases(BASE, OUT))
        self.assertEqual(len(cases), 11)
        for label, x in cases.items():
            for jd in (b.REF_A, b.EPOCH):
                with self.subTest(case=label, epoch=jd):
                    masses, r, v = dyn.state(x, jd)
                    self.assertTrue(np.all(masses > 0))
                    self.assertAlmostEqual(masses.sum(), 1.10)
                    np.testing.assert_allclose(masses @ r, 0, atol=1e-10)
                    np.testing.assert_allclose(masses @ v, 0, atol=1e-10)
                    t = np.array([jd])
                    sky, rv = b.outer(t, x, 1.10, 25.17)
                    rel = sky - b.reflex(t, x[6:])
                    np.testing.assert_allclose(r[2, :2] - r[0, :2], rel[:, 0], atol=1e-10, rtol=0)
                    va = -0.40 / 1.10 * rv + b.inner(t, x[6:], b.REF_A)[2]
                    self.assertAlmostEqual(v[0, 2] * b.SPEED, va[0], delta=1e-6)
                    self.assertAlmostEqual(v[2, 2] * b.SPEED, 0.70 / 1.10 * rv[0], delta=1e-6)

    @unittest.skipUnless((OUT / "interactions.json").is_file(), "Optional integration absent")
    def test_archived_interactions(self):
        config = json.loads((OUT / "interactions.json").read_text())
        self.assertEqual(config["samples"], [149, 103, 10, 6])
        raw = {Path(f).name: DATA / f for f in b.FILES}
        raw.update({Path(f[0]).name: IMAGING / f[0] for f in sp.SOURCES})
        for name, digest in config["input_sha256"].items():
            if name.endswith(".tsv"):
                source = (BASE if name in ("fixed.tsv", "free.tsv") else OUT) / name
            else:
                source = raw[name]
                if not source.exists():
                    continue
            self.assertEqual(b.provenance([source])[name], digest, name)
        rows = records("interactions")
        self.assertEqual(len(rows), 22)
        grid = {(name, epoch) for name, _ in dyn.cases(BASE, OUT) for epoch in [b.REF_A, b.EPOCH]}
        self.assertEqual({(r["case"], float(r["anchor_jd"])) for r in rows}, grid)
        for r in rows:
            for key, limit in [
                ("max_rel_energy_change", 1e-7),
                ("max_tolerance_delta_mps", 0.001),
                ("max_tolerance_delta_mas", 0.001),
                ("rms_A_mps", 0.24),
                ("rms_B_mps", 0.001),
                ("max_sky_mas", 0.019),
            ]:
                self.assertLess(float(r[key]), limit)
            self.assertEqual(
                float(r["future_detrended_rms_mps"]) > 1, r["case"] == "motion_A_A_free"
            )
        events = records("periastron_check")
        self.assertEqual(len(events), 14)
        for row in events:
            self.assertLess(float(row["max_solver_velocity_difference_mps"]), 0.003)
            self.assertLess(float(row["max_solver_sky_difference_mas"]), 0.001)
        feb = [r for r in events if r["date_utc"] == "2031-02-15"]
        self.assertEqual({float(r["anchor_jd"]) for r in feb}, {b.REF_A, b.EPOCH})
        for row in feb:
            self.assertTrue(-1.65 < float(row["periastron_shift_d"]) < -0.4)
            self.assertTrue(1 < float(row["nominal_days_after"]) < 1.2)

    @unittest.skipUnless((OUT / "gap_timing.tsv").is_file(), "Optional gap check absent")
    def test_gap_timing(self):
        dates = {}
        bounds = set()
        for r in records("gap_timing"):
            earlier, later = float(r["previous_rv_jd"]), float(r["next_rv_jd"])
            bounds.add((earlier, later))
            t = float(r["interacting_periastron_jd"])
            self.assertLess(float(r["tolerance_delta_d"]), 1e-5)
            self.assertAlmostEqual(
                t, float(r["nominal_periastron_jd"]) + float(r["periastron_shift_d"])
            )
            self.assertTrue(earlier < t < later)
            dates[r["case"], float(r["anchor_jd"])] = t
        self.assertEqual(len(bounds), 1)
        if OBSERVED:
            times = b.load(DATA)[0][0]
            start, end = bounds.pop()
            self.assertEqual(np.count_nonzero((times > start) & (times < end)), 0)
        for epoch in (b.REF_A, b.EPOCH):
            dt = dates["original_high", epoch] - dates["original_moderate", epoch]
            self.assertTrue(135 < abs(dt) < 138)

    @unittest.skipUnless((OUT / "encounters.tsv").is_file(), "Optional encounter screen absent")
    def test_archived_encounters(self):
        rows = records("encounters")
        self.assertEqual(len(rows), 22)
        for name, _ in dyn.cases(BASE, OUT):
            pair = [r for r in rows if r["case"] == name]
            self.assertEqual({float(r["epsilon"]) for r in pair}, {1e-9, 1e-11})
            for r in pair:
                self.assertLess(float(r["max_relative_energy_change"]), 1e-6)
                self.assertIn(r["stop"], ["approach", "distance", "horizon"])
                if r["stop"] == "horizon":
                    self.assertAlmostEqual(float(r["elapsed_yr"]), 5000.0)
                else:
                    self.assertTrue(0 < float(r["elapsed_yr"]) <= 5000)

    @unittest.skipUnless((OUT / "long_orbits.tsv").is_file(), "Optional long integration absent")
    def test_long_orbits(self):
        self.check_long_rows(records("long_orbits"), b.EPOCH)

    @unittest.skipUnless((OUT / "long_epoch_check.tsv").is_file(), "Optional epoch check absent")
    def test_alternate_initial_epoch(self):
        self.check_long_rows(records("long_epoch_check"), b.REF_A)

    def check_long_rows(self, rows, epoch):
        orbits = dict(dyn.cases(BASE, OUT))
        mass = dyn.MA + dyn.MB
        periods = {
            name: (b.state(x, mass, dyn.PLX)[2] ** 3 / mass) ** 0.5 for name, x in orbits.items()
        }
        expected = {
            (name, direction, eps)
            for name, period in periods.items()
            if period > 5000 and (epoch == b.EPOCH or name == "original_free")
            for direction in [-1, 1]
            for eps in [1e-9, 1e-11]
        }
        self.assertEqual(len(rows), len(expected))
        for row in rows:
            self.assertEqual(float(row["anchor_jd"]), epoch)
            target, actual = float(row["target_yr"]), float(row["elapsed_yr"])
            name = row["case"]
            expected.remove((name, np.sign(actual), float(row["epsilon"])))
            self.assertAlmostEqual(float(row["initial_period_yr"]), periods[name], places=5)
            self.assertTrue(0 <= abs(target) - 3 * periods[name] < 5)
            self.assertTrue(0 < actual / target <= 1)
            self.assertLess(float(row["max_relative_energy_change"]), 1e-6)
            if row["stop"] == "horizon":
                self.assertEqual(actual, target)
            elif row["stop"] == "distance":
                self.assertGreaterEqual(float(row["final_max_barycentric_r_au"]), 10000)
            else:
                self.assertEqual(row["stop"], "approach")
                self.assertLessEqual(float(row["closest_sampled_au"]), 0.01)
            # The reported osculating outer axis must obey the vis-viva equation.
            inv_a = 2 / float(row["final_outer_r_au"]) - float(row["final_outer_v_auyr"]) ** 2 / (
                dyn.GM * mass
            )
            self.assertAlmostEqual(inv_a, 1 / float(row["final_outer_a_au"]), places=10)
            self.assertEqual(inv_a < 0, float(row["final_outer_e"]) > 1)
            if name == "original_free" and epoch == b.EPOCH:
                self.assertLess(inv_a, 0)
                self.assertGreater(float(row["final_outer_r_au"]), 6000.0)
        self.assertFalse(expected)

    def test_unseen_epochs(self):
        rows = records("speckle_sources")
        self.assertEqual([r["matched_row"] for r in rows], ["2", "", "3", "", "4", "5", "6"])
        self.assertEqual(rows[2]["radial_internal_mas"], "")
        flip = float(rows[1]["published_PA_deg"]) - float(rows[1]["trial_PA_deg"])
        self.assertAlmostEqual(flip, 180.0)
        chord = json.loads((OUT / "speckle.json").read_text())["chord"]
        self.assertAlmostEqual(chord["sep_difference_mas"], 10.0285, places=4)
        self.assertAlmostEqual(chord["sky_difference_mas"], 11.5007, places=4)
        self.assertEqual(len(records("extra_predictions")), 6)

    def test_held_out_scoring(self):
        rows = records("held_out")
        stats = json.loads((OUT / "holdouts.json").read_text())
        self.assertEqual(len(rows), 22)
        for mode in ("fixed", "free"):
            single = [r for r in rows if r["mode"] == mode and r["n_train"] == "8"]
            self.assertEqual(sorted(int(r["row"]) for r in single), list(range(1, 10)))
            score = sum(
                float(r["delta_sep_quoted"]) ** 2 + float(r["delta_PA_quoted"]) ** 2 for r in single
            )
            self.assertAlmostEqual(score, stats["singles"][mode]["heldout_score_sum"], places=7)
            self.assertTrue(
                all(
                    float(r["near_min_delta_mas"])
                    <= float(r["delta_sep_mas"])
                    <= float(r["near_max_delta_mas"])
                    for r in single
                )
            )

    def test_visibility_and_spacing(self):
        grid = records("cadence_visibility")
        time = {r["date_utc"]: float(r["jd_utc"]) for r in grid}
        star, sun = rv.degrees_above_horizon(np.array(list(time.values())))
        self.assertTrue(np.all((star >= 45) & (sun <= -18)))
        for r in grid:

            def minutes(s):
                h, m = map(int, s.split(":"))
                return h * 60 + m

            self.assertGreaterEqual(minutes(r["end_utc"]) - minutes(r["start_utc"]), 120)
        for label, obs in cadence.schedules():
            self.assertTrue(np.all(np.diff([time[t] for t in obs]) >= 21), label)
        for r in records("schedule"):
            self.assertEqual(int(r["candidates"]), 124 if r["horizon"] == "2027" else 1768)
            self.assertLess(abs(float(r["free15"]) - float(r["free42"])), 0.02)

    def test_probabilities_and_repeated_draws(self):
        table = records("cadence")
        for r in table:
            acc = (float(r["near_correct"]) + float(r["long_correct"])) / 2
            self.assertAlmostEqual(acc, float(r["balanced"]))
            self.assertGreaterEqual(acc, 0.0)
            self.assertLessEqual(acc, 1.0)

        def get(prog, case):
            return float(
                next(r["balanced"] for r in table if r["program"] == prog and r["scenario"] == case)
            )

        self.assertGreater(get("extended6", "quadratic20"), get("compact6", "quadratic20") + 0.15)
        self.assertAlmostEqual(
            get("extended6", "linear10"), get("extended6", "reverse"), delta=0.025
        )
        analytic = next(
            r
            for r in records("period_tests")
            if r["reference"] == "P925_1001" and r["goal"] == "curvature_dates"
        )
        self.assertAlmostEqual(float(analytic["balanced"]), get("three", "linear10"), delta=0.015)
        info = json.loads((OUT / "rv_posterior.json").read_text())
        self.assertTrue(all(s["ess"] > 1000 for m in info["models"].values() for s in m))

    def test_imaging_geometry(self):
        rows = records("imaging")
        z = {
            (r["date_utc"], r["orbit"]): float(r["north_mas"]) + 1j * float(r["east_mas"])
            for r in rows
        }
        for r in rows:
            xy = z[r["date_utc"], r["orbit"]]
            self.assertAlmostEqual(abs(xy), float(r["sep_mas"]))
            self.assertAlmostEqual(np.angle(xy, deg=True) % 360, float(r["PA_deg"]))
        for r in records("contrast"):
            day = r["date_utc"]
            self.assertAlmostEqual(
                abs(z[day, r["first"]] - z[day, r["second"]]), float(r["sky_distance_mas"])
            )

    def test_saved_scores_and_bounds(self):
        groups = {}
        for r in records("catalogue_fits"):
            if r["converged"] == "True":
                groups.setdefault((r["test"], r["mode"]), float(r["chi2"]))
        for mode in ["fixed", "free"]:
            self.assertLessEqual(groups["hip_floor2", mode], groups["hip_floor2_link", mode] + 1e-5)
        self.assertEqual(len(records("inclination")), 12)
        for r in records("inclination"):
            self.assertEqual(float(r["P_A_d"]), 963.0)
            self.assertAlmostEqual(
                np.cos(np.radians(float(r["folded_deg"]))), abs(float(r["cos_i_A"]))
            )
            self.assertGreaterEqual(float(r["delta_deviance"]), 0.0)

    @unittest.skipUnless(OBSERVED, "Needs local HD 41004 observations")
    def test_rebuild_held_out_predictions(self):
        data = b.load(DATA)
        scores = records("held_out")
        for r in records("fold_fits"):
            omitted = tuple(int(k) - 1 for k in r["omitted"].split("-"))
            model = ho.train(data, omitted)
            residual = model.residual(b.unpack(r))
            self.assertAlmostEqual(residual @ residual, float(r["chi2"]), places=5)
            for i in omitted:
                self.assertNotIn(data[2][0, i], model.rel[0])
                real = ho.score(r, data[2][:, i], model)
                saved = next(
                    u
                    for u in scores
                    if u["omitted"] == r["omitted"]
                    and u["mode"] == r["mode"]
                    and int(u["row"]) == i + 1
                )
                for key, val in real.items():
                    self.assertAlmostEqual(val, float(saved[key]), places=5)

    @unittest.skipUnless(
        OBSERVED and HIP.exists() and (IMAGING / sp.SOURCES[0][0]).exists(),
        "Needs Hipparcos and imaging mirrors",
    )
    def test_local_scenarios_and_robust_scores(self):
        data = b.load(DATA)
        original = data[2].copy()
        hip = audit.hipparcos(HIP)
        rows = sp.compare(sp.published(IMAGING), original)
        back = dict(audit.scenarios(data, hip))
        alt = dict(sp.alternatives(data, hip, rows))
        np.testing.assert_array_equal(data[2], original)
        self.assertEqual(alt["normal"].rel.shape, (5, 11))
        self.assertTrue(np.all(alt["normal"].rel[2, 1:] >= 2.0))
        self.assertTrue(np.all(np.diff(alt["student"].rel[0]) > 0))
        self.assertEqual(back["hip_main"].rel[1, 0], 541.0)
        self.assertEqual(back["hip_main"].rel[2, 0], 33.0)
        for table, models, field in [
            ("catalogue_fits", back, "chi2"),
            ("augmented_fits", alt, "deviance"),
            ("inclination", alt, "deviance"),
        ]:
            for r in records(table):
                x = b.unpack(r)
                model = models[r["test"]]
                y = b.Joint.residual(model, x)
                n = model.na + model.nb
                total = y @ y
                if isinstance(model, sp.Student):
                    pairs2 = y[n : n + 2 * len(model.rel[0])].reshape(2, -1)[:, 1:]
                    q = np.sum(pairs2 ** 2, axis=0)
                    total += np.sum(6 * np.log1p(q / 4) - q)
                self.assertAlmostEqual(total, float(r[field]), places=5)

    def test_four_period_classes(self):
        table = records("period_confusion")
        published = {("compact6", "1"): (1171, 3423), ("extended6", "1"): (1449, 2135)}
        for tag in set((r["program"], r["degree"]) for r in table):
            rows = [r for r in table if (r["program"], r["degree"]) == tag]
            self.assertEqual([int(r["true_band"]) for r in rows], [1, 2, 3, 4])
            C = np.array([[float(r[f"assigned_{i}"]) for i in range(1, 5)] for r in rows])
            np.testing.assert_allclose(C.sum(axis=1), 1.0)
            self.assertAlmostEqual(C.trace() / 4, float(rows[0]["balanced"]))
            if tag in published and OUT.resolve() == (HERE / "followup").resolve():
                identified = C[:, 1] * [int(r["mc_per_band"]) for r in rows]
                self.assertEqual((identified[1], identified.sum()), published[tag])
        draws = np.array(
            [[p, 0.3, 0.0, 0.5, 10.0] for p in [500, 924.9, 925, 1001, 1001.1, 1299.9, 1300, 1600]]
        )
        self.assertEqual(
            [len(v) for v in cadence.four_groups(draws, np.array([2450000.0]))], [2, 2, 2, 2]
        )

    def test_scan_contrasts(self):
        rows = records("hipparcos_contrasts")
        self.assertEqual(len(rows), 20)
        for r in rows:
            if r["second"].endswith("edge"):
                self.assertLess(float(r["separation_norm"]), 1.0)
        info = json.loads((OUT / "hipparcos.json").read_text())
        self.assertEqual((info["accepted"], info["distinct_orbits"]), (117, 39))
        self.assertEqual(info["null"][0]["n_contrasts"], 112)

    @unittest.skipUnless(
        (DATA / hip_scan.FILENAME).exists(), "Needs the local Hipparcos-2 abscissae"
    )
    def test_hipparcos_projector(self):
        scan, bad = hip_scan.load_scans(DATA / hip_scan.FILENAME)
        self.assertEqual(bad, 0)
        for rho in [0.0, 0.5]:
            Q, delta, H = hip_scan.projector(scan, rho)
            sigma = scan["SRES"]
            g = scan["IORB"]
            C = np.diag((1 - rho) * sigma ** 2) + rho * np.outer(sigma, sigma) * (
                g[:, None] == g[None, :]
            )
            np.testing.assert_allclose(Q @ C @ Q.T, np.eye(len(scan) - 5), atol=1e-12)
            np.testing.assert_allclose(Q @ H, 0.0, atol=1e-12)
            rhs = scan["RES"] - H @ delta
            self.assertAlmostEqual(
                np.linalg.norm(Q @ scan["RES"]) ** 2, rhs @ np.linalg.solve(C, rhs), places=8
            )

    @unittest.skipUnless(
        OBSERVED and (DATA / hip_scan.FILENAME).exists() and (IMAGING / sp.SOURCES[0][0]).exists(),
        "Needs the scans and speckle tables",
    )
    def test_joint_scan_scores_and_no_catalogue_reuse(self):
        data = b.load(DATA)
        pubs = sp.compare(sp.published(IMAGING), data[2])
        scan, _ = hip_scan.load_scans(DATA / hip_scan.FILENAME)
        models = dict(hip_joint.models(data, pubs, scan))
        first = {}
        for row in records("hip_joint") + records("hip_extra_starts") + records("hip_refined"):
            tag, kind = row.get("test", "primary"), row.get("mode", "free")
            model = models[tag]
            x = b.unpack(row)
            y = model.residual(x)
            self.assertAlmostEqual(y @ y, float(row["deviance"]), places=5)
            n = model.na + model.nb
            self.assertEqual(y[n], 0.0)
            self.assertEqual(y[n + len(model.rel[0])], 0.0)
            if tag != "no_hip":
                self.assertAlmostEqual(np.sum(y[-112:] ** 2), float(row["scan_chi2"]), places=6)
                self.assertAlmostEqual(
                    float(row["scan_chi2"]) - model.null, float(row["scan_delta_vs_null"]), places=6
                )
            if row["converged"] == "True":
                first[tag, kind] = min(first.get((tag, kind), np.inf), float(row["deviance"]))
        for name in models:
            self.assertLessEqual(first[name, "free"], first[name, "fixed"] + 1e-5)
        for mode in ["fixed", "free"]:
            self.assertLessEqual(first["unlinked", mode], first["primary", mode] + 1.0e-5)
        model = models["primary"]
        x = b.unpack(records("hip_joint")[0])
        y = model.residual(x)
        model.rel[1, 0] += 500.0
        model.rel[3, 0] += 20.0
        np.testing.assert_allclose(model.residual(x), y, atol=1e-12)

    def test_start_and_provenance(self):
        starts = records("hip_extra_starts")
        self.assertEqual(sorted(int(r["trial"]) for r in starts), list(range(1, 23)))
        for sign in [-60.0, 60.0]:
            self.assertEqual(sum(float(r["start_z_au"]) == sign for r in starts), 11)
        run = json.loads((OUT / "holdouts.json").read_text())
        self.assertEqual(
            run["code_sha256"], b.provenance([HERE / "holdouts.py", HERE / "binary.py"])
        )
        chosen = min(starts, key=lambda r: float(r["deviance"]))
        refinements = records("hip_refined")
        self.assertEqual(refinements[0]["start"], "extra_" + chosen["trial"])
        for test in ["no_hip", "primary", "flux", "grouped", "unlinked"]:
            self.assertTrue(
                any(r["converged"] == "True" and r["test"] == test for r in refinements)
            )

    def test_hgca_scores_and_identifiers(self):
        raw = json.loads((OUT / "hgca.json").read_text())
        err = np.array(raw["covariance"])
        obs = np.array(raw["observed_east_north_masyr"])
        self.assertEqual(raw["match"]["gaia_id"], str(hgca.GAIA))
        self.assertEqual(raw["match"]["hip"], hgca.HIP)
        self.assertLess(max(abs(x) for x in raw["match"]["coordinate_residual_mas"]), 0.05)
        self.assertAlmostEqual(obs @ np.linalg.solve(err, obs), raw["catalogue_chi2"], delta=0.0001)
        self.assertGreater(raw["pf_earth_check"], 0.999)
        for r in records("hgca_checks"):
            pred = np.array([float(r["pred_" + k]) for k in ["east", "north"]])
            wide = np.array([float(r["outer_" + k]) for k in ["east", "north"]])
            inner = np.array([float(r["reflex_" + k]) for k in ["east", "north"]])
            np.testing.assert_allclose(pred, wide + inner, atol=1e-10)
            self.assertAlmostEqual(
                (pred - obs) @ np.linalg.solve(err, pred - obs), float(r["discrepancy"]), places=8
            )
            self.assertGreaterEqual(float(r["thin_p90"]), float(r["thin_p10"]))
        for r in records("hgca_fits"):
            v = np.array([float(r[key]) for key in ["pred_east", "pred_north"]]) - obs
            self.assertAlmostEqual(v @ np.linalg.solve(err, v), float(r["hgca_chi2"]), places=8)
        stale = {"HIP": dict(ID=str(hgca.HIP)), "GDR3": dict(ID=str(hgca.GAIA - 2 ** 32))}
        with self.assertRaises(ValueError):
            hgca.validate(dict(hip_id=hgca.HIP, gaia_source_id=hgca.GAIA % 2 ** 32), stale)

    def test_constant_motion_projects_to_zero(self):
        rng = np.random.default_rng(138)
        fits = []
        for epoch in [1991.0, 2016.0]:
            years = epoch + rng.uniform(-1.5, 1.5, 28)
            angles = rng.uniform(-np.pi, np.pi, 28)
            c, s = np.cos(angles), np.sin(angles)
            pf = rng.normal(size=len(c))
            sigma = rng.uniform(0.5, 3.0, len(c))
            jd = 2451545.0 + b.YEAR * (years - 2000.0)
            center = np.array([epoch + 0.4, epoch + 0.2])
            y = (12.0 + 4.0 * (years - 2000.0)) * c + (9.0 - 7.0 * (years - 2000.0)) * s + pf * 1.2
            A = hgca.projection(jd, c, s, pf, sigma, center)
            coeff = A @ y
            np.testing.assert_allclose(coeff[2:], [1.2, 4.0, -7.0], atol=1e-10)
            fits.append(np.stack([coeff, 2 * coeff], axis=1))
        np.testing.assert_allclose(
            hgca.components(*fits, np.array([25.0, 25.0]), 0.0, 0.0), 0.0, atol=1e-10
        )

    def test_mock_image_pair(self):
        rows = records("hgca_blend")
        self.assertEqual(len(rows), 72)
        for r in rows:
            if r["psf"] == "matched" and (
                r["model"] == "known_pair"
                or (r["model"] == "fixed_pair" and float(r["B_over_A"]) == 0.05625)
            ):
                self.assertLess(float(r["al_rms_mas"]), 1e-9)
            if r["model"] == "single" and float(r["B_over_A"]) == 0.05625:
                self.assertGreater(abs(float(r["delta_east_masyr"])), 0.35)
        x = np.array([[8.5, 8.2], [5.5, 5.8]])
        sep = np.array([[1.0, -2.0], [0.2, 0.1]])
        result = dict(hgca_blend.image_offsets(x, sep, 0.0, False))
        np.testing.assert_allclose(result["single"], 0.0, atol=1.0e-9)
        np.testing.assert_allclose(result["known_pair"], 0.0, atol=1.0e-9)

    @unittest.skipUnless(
        OBSERVED
        and HGCA.exists()
        and (DATA / hgca.HG).exists()
        and (DATA / hgca.GOST).exists()
        and (DATA / hip_scan.FILENAME).exists()
        and (IMAGING / sp.SOURCES[0][0]).exists(),
        "Needs the local motion catalogue and target data",
    )
    def test_local_hgca_projections_and_refits(self):
        models = dict(hgca_joint.models(DATA, HGCA, IMAGING))
        bank = hgca.bank(BASE, OUT)
        for r in records("hgca_checks"):
            pred = models[r["response"]].anomaly(b.unpack(bank[r["orbit"]]))
            np.testing.assert_allclose(
                pred.sum(axis=1), [float(r["pred_east"]), float(r["pred_north"])], atol=1e-10
            )
        best = {}
        for r in records("hgca_fits"):
            model = models[r["test"]]
            self.assertIsNone(model.P)
            v = model.residual(b.unpack(r))
            self.assertAlmostEqual(v @ v, float(r["deviance"]), places=5)
            self.assertAlmostEqual(v[-2:] @ v[-2:], float(r["hgca_chi2"]), places=5)
            self.assertEqual(v[model.na + model.nb], 0.0)
            self.assertEqual(v[model.na + model.nb + len(model.rel[0])], 0.0)
            if r["converged"] == "True":
                best.setdefault((r["test"], r["mode"]), float(r["deviance"]))
        for tag in models:
            self.assertLessEqual(best[tag, "free"], best[tag, "fixed"] + 1.0e-5)

        model = models["A_A"]
        fixed = model.d.copy()
        for row in records("motion_stress"):
            actual = np.array([float(row[k]) for k in ["shift_east", "shift_north"]])
            model.d = fixed - actual
            v = model.residual(b.unpack(row))
            self.assertAlmostEqual(v @ v, float(row["deviance"]), places=5)
            self.assertAlmostEqual(v[-2:] @ v[-2:], float(row["hgca_chi2"]), places=5)

    def test_motion_sensitivity_and_nested_bounds(self):
        targets = {}
        delta = motion_stress.bias(OUT)
        for r in records("motion_stress") + records("hgca_fits"):
            if r["test"] not in ["A_A", "primary_e80", "shift_e80", "shift"]:
                continue
            limit = 0.80 if r["test"].endswith("e80") else 0.95
            self.assertLessEqual(float(r["e_A"]), limit + 1e-10)
            if "shift_east" in r:
                value = [float(r[k]) for k in ["shift_east", "shift_north"]]
                np.testing.assert_allclose(
                    value, delta if r["test"].startswith("shift") else [0.0, 0.0]
                )
            if r["converged"] == "True":
                key = (r["test"], r["mode"])
                targets[key] = min(targets.get(key, np.inf), float(r["deviance"]))
        for mode in ["fixed", "free"]:
            for unrestricted, capped in [("A_A", "primary_e80"), ("shift", "shift_e80")]:
                self.assertLessEqual(targets[unrestricted, mode], targets[capped, mode] + 0.00001)
        for tag in ["A_A", "primary_e80", "shift_e80", "shift"]:
            self.assertLessEqual(targets[tag, "free"], targets[tag, "fixed"] + 0.00001)

    def test_mock_gaia_transits(self):
        # Test only the CSV layout, flagging and geometry. No measured transits.
        def pack(a):
            return "(" + ", ".join(str(x) for x in a) + ")"

        def exposure(number, day, ccd):
            tid = str(102403706131080548 + number)
            shared = dict(source_id=str(hgca.GAIA), transit_id=tid)
            jd = day * 86400 * 1e9 + 7.5 * 3.15576e16
            mask = ["true"] * 10
            mask[3] = "false"
            astro = dict(
                **shared,
                obs_time_tcb=pack([int(jd)] * 10),
                obs_time_bary_corr="0",
                used_by_agis_al=pack(mask),
                centroid_pos_al=pack([0] * 10),
                colour_factor_al=pack([0] * 10),
                parallax_factor_al="0",
            )

            def pixels(m):
                data = np.zeros((18, m))
                data[8, :] = 3000
                return data.ravel().tolist()

            im = dict(
                **shared,
                ccd_row=str(ccd),
                g_class="0",
                n_samp_al=pack([18] * 10),
                n_samp_ac=pack([6, 6] + [12] * 8),
                scan_pos_angle=pack([90] * 10),
                sample_size_al=pack([59] * 10),
                sample_pos_al=pack([-8 * 59] * 10),
                shear_term_al=pack([0] * 10),
                gates=pack([6] * 10),
                af19_samples=pack(pixels(6) + pixels(12) * (7 if ccd == 4 else 8)),
            )
            return im, astro

        def save(f, rows):
            with f.open("w", newline="") as s:
                wr = csv.DictWriter(s, fieldnames=list(rows[0]))
                wr.writeheader()
                wr.writerows(rows)

        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            frames, cat = map(
                list,
                zip(
                    *(
                        exposure(i, t, j)
                        for i, (t, j) in enumerate([(5, 4), (0, 3), (0.45, 4), (8, 1)])
                    )
                ),
            )
            frames[-1]["g_class"] = "1"
            # Test both a trimmed and an ESA-style padded AF9 on row 4.
            padded = frames[0]
            padded["n_samp_al"] = pack([18] * 9 + [0])
            padded["n_samp_ac"] = pack([6, 6] + [12] * 7 + [0])
            padded["af19_samples"] = pack(windows.tokens(padded["af19_samples"]) + [""] * 216)
            save(d / "images.csv", frames)
            save(d / "astrometry.csv", cat)
            with contextlib.redirect_stdout(io.StringIO()):
                windows.run(d, BASE, OUT, d / "output", False)
                with self.assertRaises(ValueError):
                    windows.run(d, BASE, OUT, d / "bad", True)
            data = sp.read_fits(d / "output/window_geometry.tsv")
            check = json.loads((d / "output/window_selection.json").read_text())
            self.assertEqual(check["counts"]["used_windows"], 22)
            self.assertEqual(check["counts"]["groups"], 2)
            self.assertEqual(check["counts"]["used_transits"], 3)
            self.assertEqual(check["rejections"]["ccd_not_used"], 3)
            self.assertEqual(data[0]["transit_id"], cat[1]["transit_id"])
            self.assertEqual({r["af"] for r in data if r["ccd_row"] == "4"}, set("1245678"))
            self.assertAlmostEqual(float(data[0]["bjd_tcb"]), b.EPOCH)
            self.assertAlmostEqual(float(data[0]["pilot_al_mas"]), 104.382)
            x = b.unpack(hgca.bank(BASE, OUT)["scan_primary_fixed"])
            sky, _ = sky_plan.geometry(x, np.array([b.EPOCH]))
            self.assertAlmostEqual(float(data[0]["scan_primary_fixed_al_mas"]), sky[0].imag)
            self.assertAlmostEqual(float(data[0]["scan_primary_fixed_ac_mas"]), sky[0].real)
            for bad in [
                frames + [frames[0]],
                [dict(frames[0], source_id=str(hgca.GAIA + 1))],
                [dict(frames[0], af19_samples="(2,3)")],
                [
                    dict(
                        padded, af19_samples=pack(windows.tokens(padded["af19_samples"])[:-1] + [1])
                    )
                ],
                [dict(padded, n_samp_al=pack([18] * 10))],
                [dict(frames[0], sample_pos_al="(1,2)")],
            ]:
                save(d / "images.csv", bad)
                with self.assertRaises(ValueError):
                    windows.run(d, BASE, OUT, d / "bad", False)
            self.assertFalse((d / "bad").exists())

    def test_gaia_sampling(self):
        summary = json.loads((OUT / "gaia_quality.json").read_text())
        self.assertEqual(summary["source"], str(hgca.GAIA))
        self.assertEqual((summary["samples"], summary["groups"], summary["matched"]), (832, 99, 40))
        self.assertLess(summary["max_time_difference_s"], 18)
        self.assertGreater(summary["parallax_factor_corr"], 0.999)
        old = {
            (r["orbit"], r["B_over_A"]): r
            for r in records("hgca_blend")
            if r["psf"] == "matched" and r["model"] == "single"
        }
        test = records("gaia_sampling")
        self.assertEqual(len(test), len(old) * 3)
        for r in test:
            ref = old[r["orbit"], r["B_over_A"]]
            self.assertEqual(int(r["n_visits"]), 99 if r["scan_set"] == "alternate" else 40)
            if r["scan_set"] != "alternate":
                for k in ["delta_east_masyr", "delta_north_masyr"]:
                    self.assertAlmostEqual(
                        float(r[k]),
                        float(ref[k]),
                        delta=0.01 if r["scan_set"] == "matched" else 1e-10,
                    )
        if (
            (DR3 / gaia_check.PARAM).exists()
            and (DR3 / gaia_check.GOST).exists()
            and (DATA / hgca.HG).exists()
        ):
            src = gaia_check.source(DATA, DR3)
            self.assertEqual(float(src["dr3_ruwe"]), summary["dr3_ruwe"])
            g, num = gaia_check.alternate(DR3)
            self.assertEqual(num, 832)
            self.assertEqual(len(g[0]), 99)
            self.assertTrue(np.all(np.diff(g[0]) > 0.01))

    def test_cadence_stress(self):
        table = records("cadence_stress")
        self.assertEqual(len(table), 48)
        ref = {
            (r["program"], r["degree"]): float(r["balanced"]) for r in records("period_confusion")
        }
        for tag in ["phase", "lowK", "reverse"]:
            for degree in ["1", "2"]:
                scores = []
                for program in ["compact6", "extended6"]:
                    rows = [
                        r
                        for r in table
                        if (r["scenario"], r["degree"], r["program"]) == (tag, degree, program)
                    ]
                    self.assertEqual([int(r["true_band"]) for r in rows], [1, 2, 3, 4])
                    C = np.array(
                        [[float(r["assigned_" + str(i)]) for i in range(1, 5)] for r in rows]
                    )
                    np.testing.assert_allclose(C.sum(axis=1), 1.0)
                    score = C.trace() / 4.0
                    self.assertAlmostEqual(score, float(rows[0]["balanced"]))
                    if tag == "reverse":
                        self.assertAlmostEqual(score, ref[program, degree], delta=0.025)
                    self.assertTrue(all(min(int(r["n_train"]), int(r["n_test"])) > 0 for r in rows))
                    scores.append(score)
                self.assertGreater(scores[1], scores[0] + 0.20)


if __name__ == "__main__":
    unittest.main()
