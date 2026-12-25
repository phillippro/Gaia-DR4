"""Post-capture sensitivity checks using small artificial records."""
from pathlib import Path
import math
import tempfile
import unittest

import numpy as np
import pandas as pd

import host
import decay


class ConditionalLag(unittest.TestCase):
    def setUp(self):
        self.x=pd.Series(dict(yr=1_000_000,a=.026,e=.001,psi=105.,wA=430.,wb=1660.))
        self.y=self.x.copy()

    def test_partial_cluster_records_only_check_a_complete_local_run(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)
            for name in ['pi','recovery']: (p/name).mkdir()
            source=p/'weak32.tsv'
            early=p/'pi/early32.tsv'
            later=p/'pi/weak32.tsv'
            full=p/'recovery/weak32.tsv'
            source.write_text('yr\treason\n1\tanchor\n2\tbudget\n')
            early.write_text('yr\treason\n1\tanchor\n2\tsample\n')
            full.write_text(source.read_text()+'3\tend\n')
            self.assertEqual(host.records(p,'weak32'),(full,early,'pi'))
            later.write_text(early.read_text())
            with self.assertRaises(AssertionError):
                host.records(p,'weak32')
            later.write_text(early.read_text()+'3\tend\n')
            self.assertEqual(host.records(p,'weak32'),(later,full,'local'))
            full.write_text('yr\treason\n3\tend\n')
            with self.assertRaises(AssertionError):
                host.records(p,'weak32')

    def test_reject_occupancy_disagreement_even_with_tiny_difference(self):
        self.x.e=.09999
        self.y.e=.10001
        self.assertFalse(host.compare(self.x,self.y)['passes'])
        self.y.e=.09999
        self.assertTrue(host.compare(self.x,self.y)['passes'])

    def test_relative_axis_and_absolute_tilt_checks(self):
        self.x.a*=1.0012
        self.assertFalse(host.compare(self.x,self.y)['passes'])
        self.x.a=self.y.a
        self.x.psi+=.11
        self.assertFalse(host.compare(self.x,self.y)['passes'])
        self.x.yr+=1.
        with self.assertRaises(AssertionError):
            host.compare(self.x,self.y)

    def test_guard_and_incomplete_overlap_leave_outcome_open(self):
        v=pd.DataFrame([self.x])
        mu=50.
        z=host.state(v,1e6,True,mu)
        self.assertEqual(z['outcome'],'hot')
        self.assertAlmostEqual(z['period_d'],365.25*math.tau*math.sqrt(self.x.a**3/mu))
        for age,ok in [(1e6,False),(2e6,True)]:
            z=host.state(v,age,ok,mu)
            self.assertTrue(np.isnan(z['loss_yr']) and np.isnan(z['period_d']))
            self.assertEqual(z['outcome'],'open')

    def test_build_comparison_uses_only_matching_times(self):
        v=pd.DataFrame([self.x]*3).assign(j=125,resolution=32,yr=[1.,2.,4.],
                                          steps=[0,10,30],reason=['anchor','sample','end'])
        other=v.assign(yr=[1.,2.,3.],psi=[105.,105.2,105.],reason=['anchor','sample','budget'])
        common=host.build_overlap(v,other)
        self.assertEqual([z['yr'] for z in common],[1.,2.])
        self.assertEqual([z['passes'] for z in common],[1,0])
        with self.assertRaises(AssertionError):
            host.build_overlap(v,other.assign(resolution=16))

    def test_scaling_applies_to_prediction_only(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'anchor'
            p.write_text('125 4 200 39.47 1.3 1e-8 1e4 100 -1 1\n1.5 .01 0 0 0 0 0 0\n.00175')
            v=pd.DataFrame(dict(group='host',resolution=16,j=125,yr=[200.,10100.,110100.],
                                t_HJ=100.,a=[.027,.026,.025],wA=400.,wb=1750.,psi=105.,spin_b=.003,e=.0001))
            regular=decay.check(v,p)
            reduced=decay.check(v,p,.1)
            self.assertAlmostEqual(reduced['coefficient']/regular['coefficient'],.1)
            self.assertAlmostEqual(reduced['ratio']/regular['ratio'],10.)
            self.assertEqual(regular['measured_a8_drop'],reduced['measured_a8_drop'])
            with self.assertRaises(AssertionError):
                decay.check(v,p,-.1)


if __name__=='__main__':
    unittest.main()
