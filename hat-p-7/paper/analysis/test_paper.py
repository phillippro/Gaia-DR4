"""Independent small examples and failure tests. Run via unittest discover."""
from collections import Counter
from itertools import product
from math import comb, isclose
import sys
import unittest

from paired import (PAPER, AGE, at, binomial_bounds, bootstrap, effect, flip,
                    forecast, interaction, pairs, rare_bounds, read, select, tails)
from labels import clean

sys.path.insert(0, str(PAPER / "followup"))
import cadence
import precision


class Inference(unittest.TestCase):
    def test_whole_draw_distribution(self):
        ds = (-3, 0, 1, 1, 4)
        brute = Counter(sum(trial) for trial in product(ds, repeat=len(ds)))
        self.assertEqual(bootstrap(ds), brute)
        directly = sorted(brute.elements())
        self.assertEqual(tails(brute, 20), (5*directly[78], 5*directly[3046]))
        flips = [sum(x*y for x,y in zip(ds,w)) for w in product([-1,1], repeat=len(ds))]
        self.assertAlmostEqual(flip(ds), sum(abs(x)>=abs(sum(ds)) for x in flips)/len(flips))

    def test_discrete_tail_and_monte_carlo(self):
        ds = (4,)*6 + (0,)*8
        p2 = sum(comb(14,k)*6**k*8**(14-k) for k in range(3))/14**14
        self.assertAlmostEqual(p2, .024811228520010088)
        self.assertEqual(tails(bootstrap(ds),56), (300/14, 1000/14))
        row = select(read("stability_agreement"), group="main", age=AGE, endpoint="loss", subset="passes")
        self.assertAlmostEqual(float(row["lo95_pp"]), 200/14)

    def test_split_difference(self):
        # Two paired draws in one stratum, three in the other.
        x, y = [1,-1], [0,1,1]
        data = [dict(id=i, loss_0=int(d<0), loss_1=int(d>0), passes=i<len(x))
                for i,d in enumerate(x+y)]
        r = interaction(data)
        samples = sorted(100*(sum(u)/2-sum(v)/3)
                         for u in product(x,repeat=2) for v in product(y,repeat=3))
        self.assertAlmostEqual(r["lo95_pp"], samples[2])
        self.assertAlmostEqual(r["hi95_pp"], samples[105])

    def test_zero_events_are_informative_but_uncertain(self):
        self.assertAlmostEqual(binomial_bounds(0,96)[1], 1-.0125**(1/96))
        self.assertAlmostEqual(binomial_bounds(96,96)[0], .0125**(1/96))
        for n in (1, 5, 18):
            for k in range(n+1):
                lo, hi = binomial_bounds(k,n)
                self.assertAlmostEqual(lo, 1-binomial_bounds(n-k,n)[1])
                self.assertLessEqual(lo, k/n)
                self.assertGreaterEqual(hi, k/n)
            for j in range(1,100):
                p = j/100
                valid = [k for k in range(n+1)
                         if binomial_bounds(k,n)[0] <= p <= binomial_bounds(k,n)[1]]
                self.assertGreaterEqual(sum(comb(n,k)*p**k*(1-p)**(n-k) for k in valid), .975-1e-12)

    def test_forbid_phase_pseudoreplication(self):
        rows = at(pairs(), group="main")
        with self.assertRaises(AssertionError):
            effect(rows[1:], "hot")
        with self.assertRaises(AssertionError):
            rare_bounds(dict(group="main", endpoint="hot", **effect(rows,"hot")[0]))
        rep = at(pairs(), group="rep")
        r = rare_bounds(dict(group="rep", endpoint="hot", **effect(rep,"hot")[0]))
        self.assertAlmostEqual(r["lo95_pp"], -4.44889785441, places=8)
        self.assertAlmostEqual(r["hi95_pp"], 6.46353629287, places=8)

    def test_margins_and_cumulative_endpoints(self):
        data = pairs()
        for g, counts in [("main", [2,1,32,58,16,23]), ("rep", [0,1,39,69,24,45])]:
            z = at(data, group=g)
            self.assertEqual(len(z), 96)
            self.assertEqual([sum(r[f+"_"+b] for r in z) for f in ("hot","loss","escape")
                              for b in ("0","1")], counts)
            for r in z:
                for b in ("0","1"):
                    self.assertLessEqual(r["escape_"+b], r["loss_"+b])
                    self.assertLessEqual(r["loss_"+b]+r["hot_"+b], 1)
                    self.assertLessEqual(r["hot_"+b], r["entry_"+b])

    def test_crossing_eligibility(self):
        for group in ("main", "rep"):
            for b in (0,1):
                q = at(read("order"), age=AGE, group=group, B=b)
                self.assertEqual(len(q), 52)
                self.assertTrue(all(float(r["qc0"]) > 10. for r in q))
                ordered = [r for r in q if r["t_c10"] and r["t_e40"] and r["t_e90"]
                           and float(r["t_c10"]) < float(r["t_e40"]) <= float(r["t_e90"])]
                self.assertEqual(len(ordered), b*{"main":24,"rep":26}[group])


class Timing(unittest.TestCase):
    def test_planning_examples(self):
        n = precision.zero_target()
        self.assertEqual(n, 299)
        self.assertLessEqual(.99**n, .05)
        self.assertGreater(.99**(n-1), .05)
        self.assertEqual(precision.paired_precision(33/96, 3/96, 5.), 427)
        with self.assertRaises(ValueError):
            precision.paired_precision(0., 0., 5.)
        with self.assertRaises(ValueError):
            precision.zero_target(0.)

    def test_reference_rates_and_clocks(self):
        a,b = at(forecast(),psi_deg=90)
        self.assertAlmostEqual(a["pdot_ms_yr"], -3.71249366128, places=8)
        self.assertAlmostEqual(a["equivalent_accel_mps_yr"], -5.84273518089, places=8)
        self.assertAlmostEqual(a["fixed_polar_time_myr"], b["fixed_polar_time_myr"]*.1)
        self.assertAlmostEqual(a["pdot_ms_yr"], b["pdot_ms_yr"]*10)
        self.assertAlmostEqual(a["lag_s"], b["lag_s"]*10)
        self.assertTrue(all(r["fixed_polar_time_myr"] == "" for r in forecast() if r["psi_deg"] != 90))

    def test_linear_ephemeris(self):
        dates = [0, 74., 981., 1500., 2400.,3500.]
        errors = [2, 4, 6, 4, 3, 5]
        norm, y = cadence.information(dates, errors)
        self.assertLess(abs(sum(r/s**2 for r,s in zip(y,errors)))/norm, 1e-12)
        self.assertLess(abs(sum(t*r/s**2 for t,r,s in zip(dates,y,errors)))/norm, 1e-9)
        self.assertTrue(isclose(cadence.information([x+2450000 for x in dates], errors)[0], norm))
        self.assertTrue(isclose(cadence.information([x*2 for x in dates], errors)[0], 4*norm))
        free = cadence.estimate(dates, errors)
        self.assertNotIn("separation", free)
        best = cadence.estimate(dates, errors, 0.)
        self.assertAlmostEqual(best["separation"], free["known_accel_separation"])
        self.assertLess(cadence.estimate(dates, errors, 1.)["separation"], best["separation"])

    def test_invalid_inputs(self):
        for d,s in [([1,2,2], [1,1,1]), ([1,2,3], [1,-1,1]), ([1,2,3],[1,1]),
                    ([1,2,float("nan")],[1,1,1]), ([1,2,3],[1,0,1])]:
            with self.assertRaises(ValueError):
                cadence.information(d,s)
        with self.assertRaises(ValueError):
            cadence.estimate([1,2,3],[1,1,1],-1)


class Typesetting(unittest.TestCase):
    def test_only_lone_year_suffix_is_removed(self):
        s = r"\bibitem[{T. Lu(2023{\natexlab{a}})Lu}]{a} Lu, 2023{\natexlab{a}},"
        self.assertEqual(clean(s), s.replace(r"{\natexlab{a}}", ""))
        double = s + "\n" + s.replace("{a}", "{b}")
        self.assertEqual(clean(double), double)


if __name__ == "__main__":
    unittest.main()
