import unittest
from itertools import product
import numpy as np
import pandas as pd

import analyse as a
import audit
import diagnostics as d
import continuation as c


class Diagnostics(unittest.TestCase):
    def test_critical_separation(self):
        x=d.stability('main')
        # Independent arithmetic from the tabulated 65, phase 2 initial state.
        self.assertAlmostEqual(x.loc[125,'a_crit'],5.0222,places=4)
        self.assertTrue(x.loc[125,'passes'])
        self.assertEqual(x.passes.sum(),112)
        self.assertEqual((x.passes & x.on_grid).sum(),88)
        self.assertFalse(x.loc[20,'passes'])
        self.assertFalse(x.loc[97,'on_grid'])

    def test_earlier_windows_do_not_see_later_events(self):
        z=pd.DataFrame({'t_e40':[22,21,-1,-1,-1,-1],
                        'yr':[30,21,9,9,9,21],
                        'state':['active','active','escape','active','stellar_encounter','active']})
        mask=d.direct_window(z,21,'e40')
        self.assertTrue(np.allclose(mask,[0.,1.,0.,np.nan,np.nan,0.],equal_nan=True))

    def test_unknown_crossings(self):
        df=pd.DataFrame({'qcmin_to_obs':[9.5,10.4,10.,10.2,9.9],
                         'status':['censored','censored','active','escape','stellar_encounter']})
        self.assertTrue(np.allclose(d.inward(df,10),[1,np.nan,0,0,1],equal_nan=True))

    def test_draw_probability(self):
        for k in range(5):
            for v in product(range(-2,3),repeat=k):
                self.assertEqual(a.sign_flip(v),audit.probability(v))

    def test_bridge_can_span_a_second_guard(self):
        first=pd.DataFrame([dict(yr=500,reason='guard_c',a=.04,e=.003,psi=92.,leg=1),
                            dict(yr=1600,reason='guard_b',a=.016,e=.001,psi=87.,leg=2)])
        bridge=pd.DataFrame([
            dict(leg=1,yr=500,state='active',snapshot='handoff'),
            dict(leg=1,yr=700,state='active',snapshot='age700',in_HJ=1,a=.03,e=.003,psi=91.),
            dict(leg=1,yr=800,state='active',snapshot='latest'),
            dict(leg=2,yr=1600,state='active',snapshot='handoff'),
            dict(leg=2,yr=1710,state='disruption_A',snapshot='latest')])
        self.assertEqual(c.classify(first,bridge,700)[:3],('split_then_IAS15',1,0))
        self.assertEqual(c.classify(first,bridge,1600)[:3],('split',1,0))
        self.assertIsNone(c.classify(first,bridge,1700))
        self.assertEqual(c.classify(first,bridge,2000)[:3],('split_then_disruption_A',0,1))

    def test_no_c_selection(self):
        x=a.initial()
        x=x[x.qc0>10]
        rows=[]
        for r in x.itertuples():
            for i,t in enumerate(a.AGES[:4]):
                rows.append(dict(j=r.j,id=r.id,phase=r.phase,B=r.B,qc0=r.qc0,age=t,yr=t,
                    state='active',dx0=0,dv0=0,warnings=0,gr=0,eps=1.e-8,Qp=1.e4,
                    B_a0=730. if r.B else -1.,B_e0=.7 if r.B else -1.,v_scale=.9 if r.B else -1.,
                    outer_error=0. if r.B else -1.,steps=i*30,t_e40=-1.,t_e90=-1.,t_HJ=-1.,
                    emax=i*.003,psi_max=i*.02,qmin=3.-i*.005,dL_L=0,dE_E=0))
        q=pd.DataFrame(rows)
        tests=d.omitted(q)
        self.assertEqual(len(tests),12)
        self.assertTrue((tests.pairs==52).all())
        self.assertEqual(tests.with_B.sum(),0)
        with self.assertRaises(AssertionError): d.omitted(q.iloc[:-1])


if __name__=='__main__':
    unittest.main()
