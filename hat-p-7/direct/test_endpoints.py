import unittest
import numpy as np
import pandas as pd
from endpoints import physical,orbit,compare_exits


class EndpointPhysics(unittest.TestCase):
    def model(self,x,speed,companion=30.,extra=None):
        m=np.array([1.,.001,.1]+([] if extra is None else [.15]))
        r=np.zeros_like(m)
        r[:2]=.009,.0007
        p=np.zeros((len(m),3))
        p[:,0]=[0,x,companion]+([] if extra is None else [extra])
        v=np.zeros_like(p)
        v[1,0]=speed
        return physical(39.476926421373,m,r,p,v)['derived']

    def test_joint_escape_test(self):
        self.assertEqual(self.model(12000,1.),'escape')
        self.assertEqual(self.model(12000,-1.),'active')
        self.assertEqual(self.model(12000,.001),'active')
        self.assertEqual(self.model(9500,2.),'active')
        self.assertEqual(self.model(12000,2.,extra=-7000.),'active')

    def test_unbound_to_A_can_return_or_stay_bound_to_the_system(self):
        latest=pd.DataFrame(dict(group='main',j=[5,7,9],id=50,phase=[0,1,2],B=1,
                                 t_wide100=3.,t_lost100=[3.,6.,6.],yr=20.,
                                 state=['disruption_A','active','escape']))
        events=pd.DataFrame(dict(group='main',j=[5,7,7,9,9],yr=[3.,3.,6.,3.,6.],
                                 mask=[6144,2048,4096,2048,4096],d=101.,dc=3.,
                                 e=[2.,.95,1.01,.94,1.1]))
        final=latest.assign(derived=latest.state,d_A=[.012,30000.,12000.],
                            d_bary=[10.,30010.,12100.],radial_speed=[-1.,.01,1.],
                            specific_energy=[-.1,-.001,.1],escape_limit=10000.)
        x=compare_exits(latest,events,final)
        self.assertEqual(list(x.escaped),[0,0,1])
        self.assertEqual(list(x.t_lost100),[3.,6.,6.])
        self.assertEqual(x.e_at_lost100.iloc[0],2.)
        with self.assertRaises(AssertionError):
            compare_exits(latest,events.iloc[1:],final)

    def test_physical_causes(self):
        self.assertEqual(self.model(.009,1.),'impact_A')
        self.assertEqual(self.model(.012,1.),'disruption_A')
        self.assertEqual(self.model(30.001,1.),'disruption_c')
        self.assertEqual(self.model(600.001,1.,extra=600.),'disruption_B')
        self.assertEqual(self.model(10.,1.,companion=.012),'stellar_encounter')

    def test_osculating_conic(self):
        for e in (1.e-5,.99,1.5):
            a,ecc,q,h=orbit(1.,np.array([2.,0.,0.]),np.array([0.,np.sqrt((1.+e)/2),0.]))
            self.assertAlmostEqual(a,2/(1-e))
            self.assertAlmostEqual(ecc,e)
            self.assertAlmostEqual(q,2.)
