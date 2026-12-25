"""Independent arithmetic and orbit checks. Run unittest discover -s tools."""
from collections import Counter
from math import sqrt, cos, sin, pi, atan2
from statistics import median
import unittest
import prepare as p
import trials as t


class Windows(unittest.TestCase):
    def test_gap_and_repeated_epoch(self):
        self.assertEqual(p.window([], 1), (None, None))
        self.assertEqual(p.window([0,0,1,2,3,4],4), (1.,.25))
        self.assertEqual(p.window([3,3,3],1), (0.,1.))
        self.assertAlmostEqual(p.window([1,1.1,1.9],1)[1],.8)
        self.assertAlmostEqual(p.window([1,1.1,1.9],1)[1],p.window([1001,1001.1,1001.9],1)[1])

    def test_period_scaling_and_table(self):
        for mass,days,n in [(.7,1127,2.18),(1.,1613,2.46),(1.2,1937,2.61)]:
            center=p.scale_period(mass,'nominal')
            self.assertEqual(round(center),days)
            self.assertAlmostEqual(p.scale_period(mass,'outer_midpoint')/center,10**.225)
            self.assertEqual(round(((1400/365.25)**2*(mass+10/1047.35))**(1/3),2),n)
        for a,period,k,scale in [(.3,.164,51.9,.014),(2.7,4.43,17.3,.129),
                                  (10,31.6,9.,.477),(20,89.4,6.4,.954)]:
            period_years=sqrt(a**3/(1+1/1047.35))
            self.assertEqual(round(period_years,3 if a<1 else (2 if a<10 else 1)),period)
            reflex=a/(1047.35+1)
            self.assertEqual(round(2*pi*reflex*t.AU_M/(period_years*p.YEAR_D*86400),1),k)
            self.assertEqual(round(50*reflex,3),scale)

    def test_windows_sanity(self):
        stats={(r['scale'],r['group']):r for r in p.read(p.CHECK/'windows.tsv')}
        for tag, counts in zip(p.SCALES,[(490,490),(490,426),(488,20),(12,0),(0,0)]):
            r=stats[tag,'all']
            self.assertEqual(tuple(int(r[f]) for f in ('rv_span_ok','gaia_span_ok')),counts)
            for k in ('rv','gaia'):
                n=sum(int(stats[tag,g][k+'_span_ok']) for g in p.GROUPS)
                self.assertEqual(n,int(r[k+'_span_ok']))
                self.assertGreaterEqual(n,int(r[k+'_phase_ok']))
        self.assertEqual(int(stats['outer_midpoint','high']['gaia_span_ok']),0)

    def test_joint_sample(self):
        joint=list(p.read(p.CHECK/'joint.tsv'))
        review=list(p.read(p.CHECK/'review.tsv'))
        pilot=list(p.read(p.CHECK/'pilot27.tsv'))
        self.assertEqual(len({r['name'] for r in joint+review}),546)
        self.assertEqual(len({r['dr4_id'] for r in joint}),490)
        self.assertTrue(all(len(r['dr4_id'])>14 and r['dr4_id'].isdigit() for r in joint))
        self.assertTrue(all(int(r['n_gaia'])>=13 for r in joint))
        counts=Counter((r['group'],r['rv_count_tercile']) for r in pilot)
        self.assertEqual(len(counts),9)
        self.assertEqual(set(counts.values()),{3})
        self.assertFalse(set(v['name'] for v in pilot)&set(p.BENCH))
        self.assertTrue({r['name'] for r in pilot}<={r['name'] for r in joint})
        labels = {'rv_trend','cls_codes','oo_entry','in_448','in_837','hgca_chisq'}
        self.assertFalse(set(pilot[0])&labels)

    def test_rv_groups(self):
        rows=list(p.read(p.CHECK/'same_time_rv.tsv'))
        n=Counter((r['name'],r['tel'],r['jd']) for r in rows)
        ids={(r['name'],r['jd'],r['tel'],r['mnvel'],r['errvel'],r['sval'],r['obs'],r['cts']) for r in rows}
        self.assertEqual(len(n),255)
        self.assertEqual(len(rows)-len(ids),251)
        self.assertEqual(len(ids)-len(n),5)
        self.assertEqual(len(set(r['source_index'] for r in rows)),511)
        self.assertEqual(sorted(r['obs'] for r in rows if r['jd']=='2455880.753778'),
                         ['bj137.606','bj137.607'])

    def test_gaia_evidence(self):
        rows=list(p.read(p.AUX/'volume_efficiency_bootstrap.tsv'))
        f={r['group']:round(100*float(r['outer']),2) for r in rows if r['metric']=='p5' and r['noise']=='synthetic'}
        self.assertEqual([f[k] for k in p.GROUPS],[20.98,3.97,.18])
        r=next(r for r in p.read(p.AUX/'gilbert_periods.tsv') if r['paper_type']=='all' and r['periods']=='gold')
        self.assertEqual(tuple(int(r[k]) for k in ('n','central','n_high')),(162,80,5))
        self.assertAlmostEqual(float(r['expected']),79.3,places=2)
        r=next(r for r in p.read(p.AUX/'volume_scaling.tsv') if r['case']=='primary')
        self.assertEqual([round(float(r['mode_'+g])) for g in p.GROUPS],[1396,1426,1348])
        self.assertEqual([round(float(r[k]),3) for k in ('alpha','alpha_lo','alpha_hi','ratio','ratio_lo','ratio_hi')],
                         [.275,.162,.403,.966,.876,1.063])

    def test_cross_match(self):
        all_rows=[]
        for tag,expected in zip(('warm','intermediate','cold'),[(20,18,0),(49,49,6),(15,15,0)]):
            rows=list(p.read(p.RV/'results'/(tag+'_targets.tsv')))
            all_rows.extend(rows)
            linked=[r for r in rows if r['match']=='pass']
            agree=sum(bool(r['oo_period_days']) and abs(float(r['oo_period_days'])/float(r['period_days'])-1)<=.2
                      for r in linked)
            self.assertEqual((len(rows),len(linked),agree),expected)
        cold=[r for r in all_rows if float(r['au'])>=5.]
        self.assertEqual(len({r['name'] for r in all_rows}),61)
        self.assertEqual(len({r['name'] for r in all_rows if r['match']=='pass'}),59)
        self.assertEqual(round(median(float(r['span_per_orbit_gaia']) for r in cold),2),.25)
        self.assertEqual(sum(float(r['span_per_orbit_rv'])>=1 for r in cold),7)


class Orbits(unittest.TestCase):
    def test_case_keys(self):
        x=list(p.read(p.ROOT/'trial_inputs/truth.tsv'))
        b=list(p.read(p.ROOT/'trial_inputs/case_index.tsv'))
        self.assertEqual([{k:r[k] for k in ('case_id','name')} for r in x],b)
        self.assertEqual(Counter(r['cell']=='null' for r in x),{False:1728,True:432})
        self.assertEqual(set(Counter(r['name'] for r in x).values()),{80})
        self.assertEqual(t.signal(next(r for r in x if r['cell']=='null'),t.REFERENCE,20,.5),(0.,0.))

    def test_angle_and_flux(self):
        r=dict(cell='test',msun=1.,mj=1.,e=0.,a_au=1.,period_d=365.,cos_i=0.,
               node_rad=0.,omega_rel_rad=0.,mean_anomaly_rad=0.)
        b=1/(1+1047.35)
        k=2*pi*b*t.AU_M/(365*86400)
        vr,al=t.signal(r,t.REFERENCE,50.,0.)
        self.assertAlmostEqual(vr,-k)
        self.assertAlmostEqual(al,-50*b)
        self.assertAlmostEqual(t.signal(r,t.REFERENCE,50.,pi/2)[1],0.)
        self.assertEqual(t.signal(r,t.REFERENCE,50.,0.,b)[1],0.)
        self.assertAlmostEqual(t.signal(r,t.REFERENCE+365./2,50.,0.)[0],k)
        r['cos_i']=1.
        self.assertEqual(t.signal(r,t.REFERENCE,50.,0.)[0],0.)
        self.assertAlmostEqual(t.signal(r,t.REFERENCE+365./4,50.,pi/2)[1],-50*b)
        with self.assertRaises(ValueError): t.signal(r,0.,50.,0.)

    def test_against_true_anomaly(self):
        # Independent root solver, primary rather than relative omega, and
        # projection through true anomaly. Exercise all non-null cases.
        count=0
        for row in p.read(p.ROOT/'trial_inputs/truth.tsv'):
            if row['cell']=='null': continue
            count+=1
            a,m,M,e,P,ci,node,w,phase=[float(row[k]) for k in ('a_au','mj','msun','e','period_d','cos_i',
                                                          'node_rad','omega_rel_rad','mean_anomaly_rad')]
            jd=t.REFERENCE-675.375
            angle=(phase+2*pi*(jd-t.REFERENCE)/P)%(2*pi)
            E=pi
            for _ in range(18): E-=(E-e*sin(E)-angle)/(1-e*cos(E))
            self.assertLess(abs(E-e*sin(E)-angle),2e-13)
            nu=atan2(sqrt(1-e**2)*sin(E),cos(E)-e)
            a1=a/(1+1047.35*M/m)
            K=2*pi*a1*t.AU_M/(P*86400)*sqrt((1-ci**2)/(1-e**2))
            omega=w+pi
            expected=K*(cos(omega+nu)+e*cos(omega))
            psi=.37
            radius=a1*(1-e**2)/(1+e*cos(nu))
            scan=33*radius*(cos(nu+omega)*cos(psi-node)+sin(nu+omega)*ci*sin(psi-node))
            vr,al=t.signal(row,jd,33,psi)
            self.assertAlmostEqual(vr,expected,delta=1.e-8)
            self.assertAlmostEqual(al,scan,delta=1.e-9)
        self.assertEqual(count,1728)


if __name__=='__main__':
    unittest.main()
