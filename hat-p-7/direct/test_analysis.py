"""Logic checks for physical losses, censoring, time ordering and clustered inference."""
import itertools
from types import SimpleNamespace
import unittest

import numpy as np
import pandas as pd

import analyse as a


def sample(**overrides):
    fields=dict(group='fixture',j=8,id=51,phase=0,B=0,source=0,qc0=11.,state='active',
                yr=2000.,in_HJ=0,psi_first=-1,psi=20.,current_HJ_yr=0.,a=3.,e=.1,q=2.7,
                qc=10.9,emax=.1,qcmin=10.9,qmin=2.7,dmin=2.7,min_d_over_dis=200.,
                longest_HJ_yr=0.,max_dL_Lb=0.)
    fields.update({'t_'+k:-1 for k in a.TIMES})
    fields.update(overrides)
    return SimpleNamespace(**fields)


class Outcomes(unittest.TestCase):
    def test_identity(self):
        data=a.initial()
        self.assertEqual(len(data),192)
        self.assertEqual((data.qc0>10).sum(),104)
        self.assertEqual((data.qc0>=8).sum(),152)

    def test_mark_future_events_unknown(self):
        record=sample(t_HJ=1500,psi_first=131.,t_c10=1200)
        x=a.branch(record,sample(yr=1000.),1000.)
        self.assertEqual(x['HJ'],0)
        self.assertEqual(x['retro_first'],0)
        self.assertEqual(x['c10'],0)
        self.assertTrue(np.isnan(x['t_HJ']))
        self.assertTrue(np.isnan(x['psi_first']))
        self.assertRaises(ValueError,a.branch,record,None,1000.)

    def test_capture_is_not_survival(self):
        x=a.branch(sample(state='disruption_A',t_HJ=12,psi_first=131.),None,3000)
        self.assertEqual(x['loss'],1)
        self.assertEqual(x['escaped'],0)
        self.assertEqual(x['HJ'],1)
        self.assertEqual(x['retro_first'],1)
        self.assertEqual(x['HJ_at'],0)
        self.assertEqual(x['resident_1k'],0)
        self.assertTrue(np.isnan(x['a_at']))

    def test_model_stop(self):
        for status in ['stellar_encounter','active','failed']:
            x=a.branch(sample(state=status,t_e40=10),None,3000)
            self.assertEqual(x['e40'],1)
            self.assertEqual(x['c_before_e40'],0)
            for k in ('HJ','HJ_at','loss','e40_before_c','retro_at','resident_1k'):
                self.assertTrue(np.isnan(x[k]),k)

    def test_capture_then_censoring(self):
        x=a.branch(sample(t_HJ=20,psi_first=4.,in_HJ=1),None,3000)
        self.assertEqual(x['HJ'],1)
        self.assertEqual(x['retro_first'],0)
        self.assertTrue(np.isnan(x['HJ_at']))
        self.assertTrue(np.isnan(x['loss']))

    def test_reentry(self):
        s=sample(t_HJ=20,in_HJ=1,psi_first=100.,psi=89.,current_HJ_yr=50.)
        x=a.branch(s,s,2000.)
        self.assertEqual([x[k] for k in ('HJ','HJ_at','retro_first','retro_at','resident_1k')],
                         [1,1,1,0,0])

    def test_order(self):
        for tc,tb,expected in [(2,1,(0,1,0)),(1,2,(1,0,0)),(3,3,(0,0,1)),(-1,2,(0,0,0))]:
            s=sample(t_c10=tc,t_e40=tb)
            x=a.branch(s,s,2000.)
            self.assertEqual(tuple(x[k] for k in ('c_before_e40','e40_before_c','same_step')),expected)
        s=sample(qc0=10.,t_e40=50)
        x=a.branch(s,s,2000.)
        self.assertTrue(np.isnan(x['c10']) and np.isnan(x['c_before_e40']))
        self.assertEqual(x['e40'],1)


class Pairing(unittest.TestCase):
    def test_signs(self):
        for u in ((0,0,0),(1,-2,2,1,0),(4,4,4,4,-2)):
            brute=[abs(np.dot(u,row))>=abs(sum(u)) for row in itertools.product([-1,1],repeat=len(u))]
            self.assertEqual(a.sign_flip(u),np.mean(brute))
        self.assertEqual(a.sign_flip([4]*7+[0]*6),.015625)

    def test_clustered_contrast(self):
        x=a.initial().query('qc0>10').copy()
        x['event']=((x.B==1)&x.id.isin([51,56,59,60,65,68,70])).astype(int)
        t=a.paired(x,'event')
        self.assertEqual(t['only1'],28)
        self.assertEqual(t['positive_draws'],7)
        self.assertAlmostEqual(t['delta_pp'],100*7/13)
        self.assertAlmostEqual(t['p_flip'],.015625)
        self.assertAlmostEqual(t['lo95_pp'],100*3/13)
        self.assertAlmostEqual(t['hi95_pp'],100*10/13)

    def test_bounds_and_degenerate_interval(self):
        x=a.initial().copy()
        x['event']=0.
        t=a.paired(x,'event')
        self.assertEqual(t['p_flip'],1.)
        self.assertTrue(np.isnan(t['lo95_pp']))
        x.loc[[1,3,4],'event']=1
        x.loc[[0,2,7],'event']=np.nan
        t=a.paired(x,'event')
        self.assertAlmostEqual(t['min_delta_pp'],-100/96)
        self.assertAlmostEqual(t['max_delta_pp'],200/96)
        self.assertNotIn('p_flip',t)
        self.assertEqual((t['unknown0'],t['unknown1']),(2,1))

    def test_one_pair_replication(self):
        x=a.initial(True).copy()
        x['event']=((x.j<8)&(x.B==1)).astype(float)
        t=a.paired(x,'event')
        self.assertEqual((t['pairs'],t['draws'],t['only1']),(96,96,4))
        self.assertAlmostEqual(t['delta_pp'],100*4/96)
        self.assertAlmostEqual(t['p_flip'],.125)

    def test_all_completions(self):
        x=a.initial().copy()
        x['event']=((x.B==1)&(x.id<53)).astype(float)
        rows=[0,2,4,5,11]
        x.loc[rows,'event']=np.nan
        t=a.paired(x,'event')
        ps=[]
        for fill in itertools.product([0,1],repeat=len(rows)):
            x.loc[rows,'event']=fill
            totals=x.event.to_numpy().reshape((-1,4,2)).sum(axis=1)
            diffs=(totals[:,1]-totals[:,0]).astype(int).tolist()
            ps.append(a.sign_flip(diffs))
        self.assertEqual((min(ps),max(ps)),(t['min_p_possible'],t['max_p_possible']))


if __name__=='__main__':
    unittest.main()
