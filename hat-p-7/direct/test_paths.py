"""Sanity checks on independent orbital elements and the meaning of a tilt event."""
import unittest
import numpy as np
import pandas as pd
from audit import elements_to_vector, check_inputs
from paths import inclination_events, tidal_scales, loss_history, cascade
from mechanism import DAY_PER_YEAR
from analyse import HERE
from decay import circular_coefficient, check


class LossHistory(unittest.TestCase):
    def test_competing_and_paused_branches(self):
        sample=pd.DataFrame(dict(group='rep',age=2000000,j=[0,2,4,6,8],B=0,
                                 qc0=[11,12,13,12,10],observed_yr=[300,300,600,2000000,600],
                                 loss=[1,1,np.nan,0,1]))
        d=loss_history(sample)
        x=d[d.subset=='qc0_gt10'].set_index('yr')
        self.assertEqual(x.loc[0,'upper_after'],0)
        self.assertEqual(x.loc[300,'lower'],.5)
        self.assertEqual(x.loc[600,'open_after'],1)
        self.assertEqual(x.loc[2000000,'lower'],.5)
        self.assertEqual(x.loc[2000000,'upper_after'],.75)
        self.assertEqual(d[d.subset=='qc0_le10'].iloc[-1].lower,1.)
        with self.assertRaises(AssertionError):
            loss_history(sample.assign(loss=[1,1,0,0,1]))


class Cascade(unittest.TestCase):
    def test_early_excitation_and_ties(self):
        # Includes an entry with later disruption and a different, surviving entry.
        s=pd.DataFrame(dict(group='rep',age=40,j=[1,3,5,7,9,11],B=1,
            id=range(6),phase=0,qc0=[13,12,12,16,11,10],c10=1,e40=1,e90=1,
            t_c10=[10,10,10,10,10,10],t_e40=[9,10,12,12,12,12],
            t_e90=[18,18,12,18,18,18],t_HJ=[21,21,21,21,np.nan,21],
            HJ=[1,1,1,1,0,1],HJ_at=[1,1,np.nan,np.nan,0,1],
            loss=[0,0,np.nan,np.nan,0,0],retro_at=[0,0,np.nan,np.nan,0,0]))
        combined=s.assign(HJ_at=[1,1,0,1,0,1],loss=[0,0,1,0,0,0],retro_at=[0,0,0,1,0,0])
        a=cascade(s,combined.sample(frac=1,random_state=21),40).set_index('mode')
        self.assertTrue((a.n==5).all() and (a.c_before_e90==5).all())
        self.assertTrue((a.ordered==3).all() and (a.first_after==2).all())
        self.assertEqual(a.loc['direct','open'],2)
        self.assertEqual(a.loc['direct','first_after_hot_open'],2)
        self.assertEqual(a.loc['combined','other_active'],1)
        for k in ['loss','hot','first_after_loss','first_after_hot','first_after_retro_at']:
            self.assertEqual(a.loc['combined',k],1)
        with self.assertRaises(AssertionError):
            cascade(s.assign(HJ=np.nan),combined,40)
        with self.assertRaises(AssertionError):
            cascade(s,combined.iloc[1:],40)


class InitialStates(unittest.TestCase):
    def test_kepler_equation(self):
        for eccentricity in (0.,.7,.95):
            v=elements_to_vector(1.,1.,eccentricity,0.,0.,0.,0.)
            self.assertAlmostEqual(v[0],1-eccentricity)
            self.assertAlmostEqual(v[4],np.sqrt((1+eccentricity)/(1-eccentricity)))
            far=elements_to_vector(1.,1.,eccentricity,np.pi/2,0.,0.,np.pi)
            self.assertAlmostEqual(far[0],-1-eccentricity)
            self.assertAlmostEqual(far[5],-np.sqrt((1-eccentricity)/(1+eccentricity)))
            self.assertAlmostEqual(far[4],0)

    def test_all_states(self):
        self.assertEqual(len(check_inputs()),384)

    def test_two_body_energy(self):
        row=np.fromstring((HERE/'inputs/states.txt').read_text().splitlines()[125],sep=' ')
        days=2*np.pi*DAY_PER_YEAR/row[7]*(.03/3)**1.5
        x=pd.DataFrame([dict(group='full',j=125,id=65,phase=2,B=1,a_first=.03,
            tau_b_s=1060,tau_A_s=1.06,period_first_d=days,rdis=.013,dmin=.014,qmin=.0139,
            in_psi_interval_first=0)])
        y=tidal_scales(x).iloc[0]
        self.assertAlmostEqual(y.energy_scale_ratio, .5*row[9]/row[17]*row[18]*33)
        self.assertAlmostEqual(y.margin_per_cent,100/13)
        self.assertAlmostEqual(y.period_diff_d,days-2.204735417)


class Tilts(unittest.TestCase):
    def test_flip_without_capture(self):
        y=pd.DataFrame([dict(group='main',j=139,age=2000000,B=1,id=67,phase=1,qc0=22.,
            t_c10=np.nan,t_e40=np.nan,t_e90=np.nan,t_flip=10000.,flip=1,t_HJ=np.nan,
            retro_first=0,HJ=0,observed_yr=2000000.,status='active',a_at=3.,e_at=.03,psi_at=85.,
            HJ_at=0,retro_at=0,disrupted=0,escaped=0,loss=0)])
        ev=pd.DataFrame([dict(group='main',j=139,mask=256,yr=10000.,a=3.,e=.08,
                              psi=90.1,mutual=10.,qc=24.)])
        x,z=inclination_events(y,ev)
        self.assertEqual(x.retrograde_at_age.iloc[0],0)
        self.assertTrue(z.flipped_and_active.eq(1).all())
        self.assertTrue(z.flipped_and_first_HJ.eq(0).all())
        self.assertTrue(z.flipped_and_retrograde_at_age.eq(0).all())
        with self.assertRaises(AssertionError):
            inclination_events(y,ev.assign(yr=200.))


class Decay(unittest.TestCase):
    def test_circular_diagnostic_on_irregular_times(self):
        anchor=HERE/'results/anchors/main_097_check.txt'
        values=np.fromstring(anchor.read_text(),sep=' ')
        j,n,t,G,n0,eps,qp,hj,gr,inside=values[:10]
        M,R,m=values[10],values[11],values[18]
        C=circular_coefficient(G,M,m,R,.5/n0/1.e7)
        self.assertAlmostEqual(C/(G*(M+m)*m/M*R**5/n0*1.e-7),48*.03)
        times=np.array([t,hj+10000.,hj+19000.,hj+61000.,hj+113000.,hj+135000.])
        a=(.03**8-C*(times-times[0]))**.125
        segment=pd.DataFrame(dict(group='main',resolution=16,yr=times,j=int(j),a=a,e=0.,psi=30.,
                       wA=0.,wb=np.sqrt(G*(M+m)/a**3),spin_b=0.,t_HJ=hj))
        v=check(segment,anchor)
        self.assertAlmostEqual(v['ratio'],1.)
        self.assertEqual(v['sampled'],4)
        self.assertEqual(v['complete'],1)
        self.assertEqual(check(segment.iloc[:3],anchor)['complete'],0)
        self.assertEqual(check(segment.iloc[[0,2,3]],anchor)['sampled'],0)


if __name__=='__main__':
    unittest.main()
