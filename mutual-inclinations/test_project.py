import csv
import unittest
from inclination import mutual, power, required


class Project(unittest.TestCase):
    def test_geometry(self):
        self.assertAlmostEqual(mutual(90, 60, 0), 30)
        self.assertAlmostEqual(mutual(90, 90, 180), 180)

    def test_design(self):
        self.assertAlmostEqual(power(12, 7, giant=18), .05)
        self.assertEqual(required(7, 5), 12)
        self.assertEqual(required(12, 5), 48)

    def test_inventory(self):
        with open("hosts.csv") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 49)
        self.assertEqual(len({r["host"] for r in rows}), 49)
        self.assertEqual([sum(int(r[k]) for r in rows)
                          for k in ("xiao", "dai", "masuda")], [35, 21, 13])
