"""Replay all three examples without modifying the tracked input or output files."""

import shutil
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

ROOT = Path(__file__).resolve().parent


class PilotTest(unittest.TestCase):
    def test_reproduce_tables(self):
        with TemporaryDirectory() as tmp:
            run = Path(tmp)
            shutil.copytree(ROOT / "data", run / "data")
            shutil.copy2(ROOT / "check_windows.py", run)
            subprocess.run([sys.executable, "check_windows.py"], cwd=run, check=True)
            tables = {
                "coverage.csv": 4,
                "SLB5_visits.csv": 84,
                "SLB6_visits.csv": 82,
                "TIC119830871_visits.csv": 141,
                "TIC119830871_nearest_AF.csv": 9,
            }
            self.assertEqual(
                {p.name for p in (run / "results").glob("*.csv")}, set(tables)
            )
            for filename, count in tables.items():
                with self.subTest(table=filename):
                    actual = pd.read_csv(run / "results" / filename)
                    reference = pd.read_csv(ROOT / "results" / filename)
                    self.assertEqual(len(actual), count)
                    if "transit_id" in actual:
                        self.assertEqual(
                            actual.transit_id.tolist(), reference.transit_id.tolist()
                        )
                    pd.testing.assert_frame_equal(
                        actual, reference, check_exact=False, rtol=1e-8, atol=1e-10
                    )


if __name__ == "__main__":
    unittest.main()
