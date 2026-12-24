import unittest
import json
import numpy as np
import pandas as pd

from motion import basis, RAD,AU,RV,endpoint,transport,residual,constant_accel
from catalog import OUT,WORK,ROOT,Z,C
from field_fit import matrix
from shared import directions,check_grid,roots
from local_rv import PERIODS,project
from verify_inputs import fetch


def read(key,path=OUT):
    return pd.read_csv(path/(key+'.tsv'),sep='\t',dtype={'source_id':str})


class SpaceMotion(unittest.TestCase):
    def test_wrap_high_dec_exact_rectilinear(self):
        g=np.array([.001,78.,130.,-1777.,854.])
        dt=26.25
        theta=basis(*g[:2])
        velocity=np.r_[RV*g[2]/AU,g[3:]]@theta
        p=theta[0]-velocity*dt/RAD
        q=np.linalg.norm(p)
        ra=np.rad2deg(np.arctan2(p[1],p[0]))%360
        dec=np.rad2deg(np.arcsin(p[2]/q))
        h=np.r_[ra,dec,g[2]/q,basis(ra,dec)[1:]@velocity/q]
        self.assertGreater(ra,0.)
        np.testing.assert_allclose(residual(h,g,dt,RV),0,atol=1.e-7)
        np.testing.assert_allclose(transport(h,g)@transport(g,h),np.eye(2),atol=1.e-12)
        g[0]+=360.
        np.testing.assert_allclose(residual(h,g,dt,RV),0,atol=1.e-7)

    def test_common_acceleration(self):
        a=np.array([.003,-.012])
        z=np.r_[-a*13.,a*13.,0.]
        result=constant_accel(z,np.eye(5),26.)
        np.testing.assert_allclose([result['east'],result['north']],a)
        self.assertAlmostEqual(result['unexplained_chi2'],0.)

    def test_independent_erfa(self):
        try:
            import erfa
        except ImportError:
            self.skipTest('Optional PyERFA comparison')
        d=read('solutions').set_index('label')
        a,b=d.loc['DR4'],d.loc['Hip2']
        t=read('endpoints').query('release=="DR4" and scenario=="Hip2"').set_index('endpoint')
        g,h=t.loc['Gaia'],t.loc['Hip']
        p=erfa.starpm(*np.deg2rad([a.ra,a.dec]),g.expected_pmra/RAD/np.cos(np.deg2rad(a.dec)),
                 g.expected_pmdec/RAD,a.plx/1000,RV,2451545.,17.5*365.25,2451545.,-8.75*365.25)
        np.testing.assert_allclose(np.array(p[:2])*RAD,np.array([b.ra,b.dec])*3.6e6,
                                   rtol=0,atol=.001)
        np.testing.assert_allclose([p[2]*RAD*np.cos(p[1]),p[3]*RAD],
                    [h.expected_pmra,h.expected_pmdec],rtol=0,atol=.0001)


class Orbit(unittest.TestCase):
    def test_physical_projection(self):
        D=directions(5,5)
        self.assertEqual(len(D),2522)
        # x,y are sky coordinates. RV quadratures are dz/d(phase).
        u=np.array([.6,-.8])
        c=D@u
        x=np.column_stack([c[:,0],c[:,1],-c[:,5]])
        y=np.column_stack([c[:,2],c[:,3],c[:,4]])
        np.testing.assert_allclose(np.linalg.norm(x,axis=1),1.,atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(y,axis=1),1.,atol=1e-12)
        np.testing.assert_allclose((x*y).sum(1),0.,atol=1e-12)

    def test_grid_bound_against_naive(self):
        rng=np.random.default_rng(811)
        M=rng.normal(size=(8,6,6))
        D=directions(45,90)
        pm=rng.normal(size=(35,4))
        rv=rng.normal(size=(35,len(M),2))
        hits=check_grid(M,D,pm,rv,7.,np.zeros(len(pm),bool))
        brute=np.zeros(len(pm),bool)
        for i,m in enumerate(M):
            vals=np.c_[pm,rv[:,i]]
            for d in D:
                x=m@d
                f=x@np.linalg.lstsq(x,vals.T,rcond=None)[0]
                brute|=(f**2).sum(0)>=7.
        np.testing.assert_array_equal(hits,brute)

    def test_velocity_phase_and_gain(self):
        rng=np.random.default_rng(317)
        t=np.sort(rng.uniform(-21.,12.,220))
        ph=t[:,None]*2*np.pi/PERIODS
        y=1.9*np.cos(ph[:,55])-3.5*np.sin(ph[:,55])+.02*t
        z=np.c_[y,t,np.cos(10*t),np.sin(10*t),np.cos(ph),np.sin(ph)]
        p,b,c,q=project(z,np.zeros(len(z)),True,'common')
        self.assertEqual(np.argmax(p),55)
        np.testing.assert_allclose(b[55],[1.9,-3.5],atol=1e-8)
        np.testing.assert_allclose(roots(c)@b[:,:,None],q.transpose(0,2,1)@y[:,None],atol=1.e-8)

    def test_forward_simulation(self):
        d=read('orbit_response')
        self.assertEqual(len(d),4*len(PERIODS))
        self.assertTrue((d.gaia_p10<d.gaia_median).all() and (d.gaia_median<d.gaia_p90).all())
        self.assertTrue(np.isfinite(d.iloc[:,1:].values).all())
        m=read('window_matrices')
        q=m[m['case']=='Hip2'].iloc[:,2:].to_numpy().reshape(-1,4,4)
        self.assertTrue(np.isfinite(q).all() and np.linalg.matrix_rank(q).min()==4)

class Records(unittest.TestCase):
    @unittest.skipUnless((WORK/'dr4.csv').exists(),'Requires the public input cache')
    def test_archive(self):
        r=fetch(True)
        self.assertEqual(len(r),28)
        self.assertEqual(r['acc.csv']+r['nss.csv'],0)
        self.assertEqual(r['hip1_iad.txt'],41)

    def test_catalog_statistics(self):
        data=read('residual_cov')
        target=read('endpoints')
        r,c=matrix(data)
        self.assertGreater(np.linalg.eigvalsh(c).min(),0.)
        for j,row in enumerate(data.itertuples()):
            k=target[(target.release==row.release)&(target.scenario==row.scenario)]
            for label,sl in [('Hip',slice(0,2)),('Gaia',slice(2,4))]:
                q=k[k.endpoint==label].iloc[0]
                v=r[j,sl]
                stat=v@np.linalg.inv(c[j,sl,sl])@v
                self.assertAlmostEqual(stat,q.chi2,8)
                self.assertAlmostEqual(np.exp(-stat/2),q.p,8)

    def test_field_separation_and_ranks(self):
        tab=read('comparison_stars')
        self.assertEqual(len(tab),1217)
        self.assertFalse((tab.hip==8102).any())
        self.assertEqual(tab.hip.nunique(),len(tab))
        f=read('frame_residuals')
        train=f[(f.subset=='field')&f.quality]
        test=f[f.subset=='matched']
        self.assertEqual((len(train),len(test)),(788,80))
        self.assertTrue(set(test.hip).isdisjoint(train.hip))
        scores=read('frame_scores').query('case=="preferred" and correction=="field_fit" and subset=="matched"')
        for s in scores.itertuples():
            amp=np.hypot(test[s.endpoint+'_east'],test[s.endpoint+'_north'])
            self.assertEqual(sum(amp>=s.target_amp),s.as_large_amp)
            self.assertEqual(sum(test[s.endpoint+'_norm']>=s.target_norm),s.as_large)

    def test_scan_reconstruction(self):
        h=read('hip_deletion')
        self.assertEqual(h.loc[h.max_param.idxmin(),'omit_row'],27)
        self.assertEqual(sum(h.max_param<.005),1)
        d=read('gaia_curvature')
        np.testing.assert_allclose((1+d.exceed)/(1+d.trials),d.p)

    @unittest.skipUnless((WORK/'rv_long/joint.tsv').exists(),'Requires the private RV check')
    def test_joint(self):
        q=WORK/'rv_long'
        a=read('joint',q)
        cross=read('joint_null',q)
        spec=read('joint_spectra',q)
        self.assertTrue((spec.coherent_gain<=spec.independent_cap+1.e-8).all())
        for r in a.dropna().itertuples():
            self.assertTrue(r.p_lower<=r.grid_p<=r.p_upper)
            self.assertAlmostEqual(spec[spec['case']==r.case].coherent_gain.max(),r.grid_gain)
        self.assertEqual(sum(cross.exceeds),a.grid_count.iloc[0])
        self.assertLess(abs(read('inputs',q).ll_error).max(),1.e-5)

if __name__=='__main__': unittest.main()
