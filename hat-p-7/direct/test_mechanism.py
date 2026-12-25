"""Test secondary controls, stricter radius sensitivity and supplemental classification."""
import unittest
import numpy as np
import pandas as pd
import analyse as a
import mechanism as m
import continuation as cont


class Mechanism(unittest.TestCase):
    def test_threshold(self):
        x=a.initial().copy()
        x['group']='fixture'
        x['age']=10
        x['HJ']=0.
        x['HJ_at']=0.
        x.loc[[0,1,3],'HJ']=1
        x.loc[[1,3],'HJ_at']=1
        x.loc[[4,6],'HJ']=np.nan
        x.loc[[4,6],'HJ_at']=np.nan
        x['min_d_over_dis_to_obs']=2.
        x.loc[[0,1,3,4],'min_d_over_dis_to_obs']=[.91,1.03,1.13,1.09]
        r=pd.DataFrame(dict(snapshot=['first']*3,j=[0,1,3],min_d_over_dis=[1.20,1.04,1.13]))
        v=pd.DataFrame(m.tolerance_table(x,r)).set_index(['eta','endpoint'])
        self.assertEqual(v.loc[(2.2,'HJ'),'without'],1)
        self.assertEqual(v.loc[(2.2,'HJ_at'),'without'],0)
        self.assertEqual(v.loc[(2.2,'HJ_at'),'with_B'],1)
        self.assertEqual(v.loc[(2.2,'HJ_at'),'unknown0'],1)
        self.assertEqual(v.loc[(2.7,'HJ'),'with_B'],0)

    def test_point_control(self):
        ic=a.initial().copy()
        ic['group']='main'
        ic['age']=10_000_000
        ic['c10']=((ic.B==1)&(ic.id==51)).astype(float)
        ic['t_c10']=np.where(ic.c10==1,750.,np.nan)
        ctl=ic.copy()
        ctl['t_c10']=np.where(ctl.c10==1,720.,-1.)
        for key in ('c9','c8','c65','c3'):
            ctl['t_'+key]=-1
        ctl['yr']=10_000_000
        ctl['eps']=1.e-10
        ctl['dE_E']=1.e-14
        ctl['qstart']=ctl.qc0
        ctl['qmin']=ctl.qc0
        result,check=m.controls(ic,ctl)
        self.assertEqual(result.iloc[0].with_B,4)
        self.assertEqual(check.iloc[1].both,4)
        self.assertEqual(check.iloc[1].median_delay_yr,30.)

    def test_period_uses_starting_mean_motion(self):
        row=pd.Series({'n0':2.*np.pi})
        self.assertAlmostEqual(m.period_days(row,3.),365.25)
        self.assertAlmostEqual(m.period_days(row,.03),.36525)
        self.assertTrue(np.isnan(m.period_days(row,-1.)))

    def test_derived_period_independent_of_lag_precision(self):
        x=pd.DataFrame({'j':[125,125,125],'group':['full','rep','main'],'tau_A':[1.,0.,.1]})
        d=m.with_motion(x)
        self.assertEqual(d.n0.iloc[0],d.n0.iloc[2])
        self.assertNotEqual(d.n0.iloc[0],d.n0.iloc[1])
        v=np.fromstring((m.RESULTS/'anchors/full_125_check.txt').read_text(),sep=' ')
        for axis in [.0254448380255,.0254447323678]:
            measured=m.period_days(d.iloc[0],axis)
            expected=365.25*2.*np.pi*np.sqrt(axis**3/(v[3]*(v[10]+v[18])))
            self.assertAlmostEqual(measured,expected,places=14)

    def test_no_label_from_guard(self):
        split=pd.DataFrame([dict(yr=500,reason='guard_b',a=.015,e=.004,psi=80.)])
        self.assertIsNone(cont.classify(split,None,1000))
        b=pd.DataFrame([dict(yr=550,state='disruption_A',snapshot='latest')])
        r=cont.classify(split,b,1000)
        self.assertEqual(r[:3],('split_then_disruption_A',0,1))
        self.assertIsNone(cont.classify(split,b,510))
        b.loc[0,'state']='stellar_encounter'
        self.assertIsNone(cont.classify(split,b,1000))
        self.assertEqual(cont.classify(split,b,500)[:3],('split',1,0))

    def test_no_supplement_without_validation(self):
        base=a.initial().copy()
        base['group']='main'
        base['age']=2_000_000
        for k in ['a_at','e_at','psi_at','HJ_at','loss','HJ']: base[k]=0.
        base.loc[7,'HJ']=1.
        base.loc[7,['HJ_at','loss']]=np.nan
        s=pd.DataFrame([dict(group='main',j=7,resolution=n,yr=2_000_000,a=.04,e=.03,psi=4.) for n in (16,32)])
        v=pd.DataFrame([dict(group='main',j=7,resolution=n,passes=int(n==32)) for n in (16,32)])
        segments,r=cont.evaluate(base,s,v,{})
        self.assertEqual(list(segments.loc[segments.j==7,'source']),['unresolved','split'])
        self.assertEqual(list(r.loc[r.endpoint=='HJ_at','unknown1']),[1,0])

    def test_two_agreeing_extensions_required_for_each_endpoint(self):
        base=a.initial().copy()
        base['group']='main'
        base['age']=2_000_000
        outcomes=['HJ_at','retro_at','loss']
        base[outcomes]=0.
        base.loc[0:3,outcomes]=np.nan
        steps=[]
        for n in [16,32]:
            d=base.loc[0:3].copy()
            d['resolution']=n
            d.loc[0,outcomes]=[1.,0.,0.]
            d.loc[1,outcomes]=[1.,int(n==16),0.]
            d.loc[2,outcomes]=[int(n==16),0.,int(n==32)]
            if n==16: d.loc[3,outcomes]=[1.,0.,0.]
            steps.append(d)
        result,summary=cont.reconcile(base,pd.concat(steps))
        self.assertEqual(list(result.HJ_at_source.iloc[:5]),
                         ['agreed','agreed','disagreement','unresolved','IAS15'])
        self.assertTrue(np.isnan(result.loc[1,'retro_at']))
        self.assertEqual(result.loc[2,'retro_at'],0)
        self.assertTrue(np.isnan(result.loc[2,'loss']))
        warm=summary[(summary.subset=='all')&(summary.endpoint=='HJ_at')].iloc[0]
        self.assertEqual((warm.without,warm.with_B,warm.unknown0,warm.unknown1),(1,1,1,1))
        self.assertEqual((warm.direct,warm.agreed,warm.disagree,warm.unresolved),(188,2,1,1))


if __name__=='__main__':
    unittest.main()
