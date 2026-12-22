"""Offline comparisons, typed IDs, cache states, archive readiness and sensitivity."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import compare_orbits as audit
import orbit_catalog as c

HERE = Path(__file__).resolve().parent
SID = "4655804854508423296"


class CatalogueChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(c.PILOT.read_text())
        cls.fit = audit.read(HERE / "validation_801032.csv")
        cls.sens = audit.read(HERE / "sensitivity_801032.csv")
        cls.rows, cls.metrics = audit.build(cls.data, cls.fit, cls.sens)
        cls.hit = c.match(cls.data, SID)

    def test_coverage_vs_absence(self):
        self.assertEqual(c.match(self.data, "10")["status"], "uncovered")
        near = c.match(self.data, str(int(SID) + 1))
        self.assertEqual(near["status"], "covered")
        self.assertIsNone(near["nss"])
        with self.assertRaises(ValueError):
            c.match(self.data, float(SID))

    def test_solution_precedence(self):
        e = self.data["records"][SID]
        m = self.hit
        self.assertEqual(m["nss"]["type"], "Orbital")
        self.assertEqual({r["type"] for r in m["other"]}, {"SB1", "OrbitalAlternative"})
        self.assertAlmostEqual(m["nss"]["period_d"], 55.712308, places=5)
        self.assertAlmostEqual(m["oo"]["period_d"], 55.715086, places=5)
        self.assertEqual(
            c.resolve(dict(e, supp=[dict(m["nss"], period_d=123)]))["nss"]["period_d"],
            123,
        )
        self.assertIsNone(c.resolve(dict(main=m["other"]))["nss"])

    def test_vimo_and_ties(self):
        a = self.hit["nss"]
        self.assertIsNone(c.resolve({"main": [dict(a, type="VIMO")]})["nss"])
        res = c.resolve({"main": [a, dict(a, period_d=35)]})
        self.assertIsNone(res["nss"])
        self.assertTrue(res["ambiguous"])

    def test_relative_signed_and_orientation(self):
        d = c.diff(
            dict(period_d=2.5, ecc=0.2, a_mas=1.9, i_deg=150),
            dict(period_d=2, ecc=0.0, a_mas=2.0, i_deg=30),
        )
        self.assertEqual(d["period_d"], 25.0)
        self.assertAlmostEqual(d["a_mas"], -5.0)
        self.assertEqual(d["ecc"], 0.2)
        self.assertEqual(d["i_deg"], 120)
        self.assertIsNone(c.diff(None, self.hit["nss"]))

    def test_complete_matched_samples(self):
        self.assertEqual(len(self.rows), 197)
        for ref, n, base, wide in [("nss", 197, 148, 155), ("oo", 150, 132, 141)]:
            for f, k in [("base", base), ("wide", wide)]:
                g = next(
                    r
                    for r in self.metrics
                    if (r["reference"], r["sample"], r["fit"]) == (ref, "all", f)
                )
                self.assertEqual((g["n"], g["within_5pct"]), (n, k))
        self.assertEqual(sum(r["oo_flag_bits"] == 0 for r in self.rows), 139)

    def test_joint_thresholds(self):
        self.assertEqual(sum(r["base_nss_joint"] is True for r in self.rows), 113)
        self.assertEqual(sum(r["base_oo_joint"] is True for r in self.rows), 124)
        example = next(r for r in self.rows if r["source_id"] == "4655675936766730624")
        self.assertLess(abs(example["base_nss_dP_pct"]), 0.3)
        self.assertGreater(example["base_nss_da_pct"], 140)
        self.assertFalse(example["base_nss_joint"])

    def test_included_outputs(self):
        for name, data in [
            ("orbit_comparison_197.csv", self.rows),
            ("orbit_metrics.csv", self.metrics),
        ]:
            rows = audit.read(HERE / name)
            self.assertEqual(len(data), len(rows))
            for x, y in zip(data, rows):
                for field, v in x.items():
                    if isinstance(v, float):
                        self.assertAlmostEqual(v, float(y[field]), places=8)
                    else:
                        self.assertEqual("" if v is None else str(v), y[field])

    def test_local_reload_and_error(self):
        with (
            tempfile.TemporaryDirectory() as d,
            patch.object(c.requests, "get", side_effect=AssertionError),
        ):
            f = Path(d) / "catalogs/orbits_801032.json"
            self.assertEqual(c.compare(d, "801032", SID, None)["status"], "covered")
            self.assertEqual(c.compare(d, "801031", SID, None)["status"], "uncovered")
            c.publish(f, dict(self.data, format="wrong"))
            self.assertEqual(c.compare(d, "801032", SID, None)["status"], "error")
            c.publish(f, self.data)
            self.assertEqual(
                c.compare(d, "801032", SID, self.hit["oo"])["oo_diff"]["period_d"], 0.0
            )

    def test_fits_ranges(self):
        seq = np.zeros(5500, dtype=c.OO_DTYPE)
        seq["source_id"] = int(SID) + np.arange(len(seq)) * 2

        class MockFits(c.OpenOrbit):
            def __init__(self):
                pass

            def read(self, i, j):
                return seq.tobytes()[i - c.START : j - c.START]

        with patch.object(c, "NROWS", len(seq)):
            for start, stop in [(0, 0), (1, 4100), (3271, 5499)]:
                got, _ = MockFits().interval(int(SID) + 2 * start, int(SID) + 2 * stop)
                np.testing.assert_array_equal(
                    got["source_id"], seq["source_id"][start : stop + 1]
                )
            seq["source_id"][11] = seq["source_id"][10]
            with self.assertRaises(ValueError):
                MockFits().interval(int(SID), int(SID) + 60)

    def test_safety_of_failed_publish(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "snapshot.json"
            c.publish(dest, dict(valid=True))
            with self.assertRaises(ValueError):
                c.publish(dest, dict(interval=float("nan")))
            self.assertTrue(json.loads(dest.read_text())["valid"])


if __name__ == "__main__":
    unittest.main()
