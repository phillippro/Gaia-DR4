"""Endpoint and handoff bookkeeping, without running a numerical trajectory."""
from types import SimpleNamespace
import tempfile
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from continuation import split_tables, counts_by_age, monitored_span
from survivors import describe, nearest
from settings import categories, time_spans
from analyse import save


class Comparisons(unittest.TestCase):
    def test_simultaneous_obliquity_and_period(self):
        ref=SimpleNamespace(n0=1.5)
        # The closest period in the angle band is not the closest overall.
        # Exclude the pre-entry state, high e, the boundary and duplicate times.
        x=pd.DataFrame(dict(yr=[9.,10.,11.,12.,12.,13.,14.],
                            a=[.038,.038,.038,.038,.027,.029,.038],
                            e=[.01,.01,.1,.01,.01,.01,.01],
                            psi=[100.,11.,100.,97.,96.,91.,111.]))
        v=nearest(x,10.,ref)
        self.assertEqual((v['times'],v['band_times']),(4,2))
        self.assertEqual((v['yr'],v['psi_deg']),(10.,11.))
        self.assertEqual((v['band_yr'],v['band_psi_deg']),(13.,91.))
        self.assertAlmostEqual(v['band_period_d'],2*np.pi*365.25/1.5*(.029/3.)**1.5)
        u=nearest(x,14.,ref)
        self.assertEqual(u['band_times'],0)
        self.assertTrue(np.isnan(u['band_period_d']) and np.isnan(u['band_psi_deg']))

    def test_residence_ends_on_first_monitored_exit(self):
        s=pd.DataFrame(dict(yr=[200.,400.,900.],a=.03,e=.001,first_out=-1.))
        b=pd.DataFrame(dict(first_exit=[-1.,520.,1200.]))
        z=monitored_span(s,b,1200.,'disruption_A')
        self.assertEqual(z['span_end'],'orbit_exit')
        self.assertEqual(z['monitored_span_yr'],320.)
        z=monitored_span(s,None,900.,'guard_c')
        self.assertTrue(np.isnan(z['first_exit_after_anchor']))
        self.assertEqual(z['span_end'],'observation_end')
        z=monitored_span(s,b.iloc[[2]],1200.,'disruption_A')
        self.assertEqual(z['span_end'],'physical_loss')
        s.loc[1,'first_out']=271.
        self.assertEqual(monitored_span(s,b,1200.,'disruption_A')['monitored_span_yr'],71.)

    def test_comparable_crossing_times_only(self):
        events=pd.DataFrame(dict(j=[1]*4+[3]*4+[5]*4,group=['main','tight','weak','full']*3,
                                 t_c10=[10,12,5,14]*3,t_e40=[30,32,39,51]*3,
                                 t_e90=[40,100,70,200,40,100,None,120,40,None,70,85]))
        flags=pd.Series(['YYYY','YYNY','Y?YY'],index=pd.Index([1,3,5],name='j'))
        z=time_spans(events.sample(frac=1,random_state=9),flags)
        self.assertEqual(z.loc[1,'all_c10_span_yr'],9)
        self.assertEqual(z.loc[1,'all_e90_span_yr'],160)
        self.assertEqual(z.loc[3,'precision_e90_span_yr'],60)
        self.assertTrue(np.isnan(z.loc[3,'all_c10_span_yr']))
        self.assertTrue(z.loc[5].isna().all())

    def test_census_counts_causes_separately_from_entry(self):
        d=pd.DataFrame(dict(group='main',age=2000000,j=[0,2,4,6,8],B=0,
                            HJ_at=[0,0,None,None,None],loss=[0,1,None,None,None],
                            HJ=[0,0,1,1,None],retro_first=[0,0,0,1,None],retro_at=[0,0,None,None,None],
                            status=['active','escape','censored','censored','failed']))
        combined=d.assign(HJ_at=[0,0,0,0,None],loss=[0,1,1,1,None],retro_at=[0,0,0,0,None])
        ext=pd.DataFrame(dict(group='main',age=2000000,j=[4,4,6,6],resolution=[16,32]*2,
                              source=['split_then_disruption_A']*3+['split_then_escape']))
        counts=counts_by_age(d,combined,ext).set_index('mode')
        columns=['n','hot','other_active','loss','open','cause_open','disruption_A','escape','failed','first_HJ']
        self.assertEqual(list(counts.loc['direct',columns]),[5,0,1,1,3,0,0,1,1,2])
        self.assertEqual(list(counts.loc['combined',columns]),[5,0,1,3,1,1,1,1,1,2])

    def test_mixed_outcomes_even_with_missing_branches(self):
        s=pd.Series(['YYYY','NNNN','NY??','NYYN','NNN?','???Y','????'])
        self.assertEqual(categories(s),dict(n=7,all_yes=1,all_no=1,mixed=2,
                                           unresolved=3,any_yes=4,any_missing=4))
        with self.assertRaises(AssertionError):
            categories(pd.Series(['YYN']))

    def fixture(self,outcome='hot',angles=(89.,89.1)):
        e=SimpleNamespace(group='main',j=3,id=50,B=1,phase=1,t_HJ=20000.,period_first_d=1.7,psi_first=87.)
        q=SimpleNamespace(HJ_at=1.,loss=0.,retro_at=0.,HJ_at_source='agreed',loss_source='agreed')
        ref=SimpleNamespace(n0=1.5)
        states=[]
        for n,ang in zip([16,32],angles):
            s=dict(group='main',j=3,age=1000000,resolution=n,HJ_at=1.,loss=0.,source='split',
                   psi_at=ang,a_at=.03,e_at=.0001)
            if outcome=='missing' and n==16:
                s.update(HJ_at=np.nan,loss=np.nan,source='unresolved')
                q.HJ_at=q.loss=q.retro_at=np.nan
                q.HJ_at_source=q.loss_source='unresolved'
            if outcome=='loss':
                s.update(HJ_at=0.,loss=1.,source='split_then_disruption_A')
                q.HJ_at=0.
                q.loss=1.
            states.append(s)
        d=pd.DataFrame(states).set_index(['group','age','j','resolution'])
        h=pd.DataFrame([dict(group='main',j=3,resolution=n,last_state='disruption_A',
                             last_method='IAS15',last_yr=900000.+n)
                        for n in [16,32]]).set_index(['group','j','resolution'])
        return describe(1000000,e,q,d,h,ref)

    def test_true_angle_both_required(self):
        a=self.fixture()
        self.assertEqual(a['in_psi_interval'],1)
        self.assertAlmostEqual(a['period_d_16'],2*np.pi*365.25/1.5*.001)
        self.assertEqual(a['period_gap_d'],0)
        b=self.fixture(angles=(82.,84.))
        self.assertTrue(np.isnan(b['in_psi_interval']))
        self.assertAlmostEqual(b['psi_gap_deg'],2.)

    def test_missing_does_not_borrow_the_other_solution(self):
        a=self.fixture('missing')
        self.assertEqual(a['outcome'],'open')
        self.assertTrue(np.isnan(a['period_d_16']) and np.isfinite(a['period_d_32']))
        self.assertTrue(np.isnan(a['in_psi_interval']))

    def test_guard_can_be_a_loss_only_after_ias(self):
        x=self.fixture('loss')
        self.assertEqual(x['outcome'],'loss')
        self.assertTrue(np.isnan(x['period_d_32']))
        self.assertEqual(x['loss_gap_yr'],16.)

    def test_computation_sites_must_be_disjoint(self):
        with tempfile.TemporaryDirectory() as d:
            folder=Path(d)
            first=pd.DataFrame([{'group':'full','j':13,'resolution':16}])
            save(first,folder/'continuations.tsv.gz')
            save(first,folder/'local_continuations.tsv.gz')
            with self.assertRaises(AssertionError):
                split_tables(folder)
            save(first.assign(resolution=32),folder/'local_continuations.tsv.gz')
            self.assertEqual(len(split_tables(folder)),2)


if __name__=='__main__':
    unittest.main()
