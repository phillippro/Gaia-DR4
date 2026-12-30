"""Cross-check the public data and products against each other and the Letter."""
from pathlib import Path
import sys,json,unittest,hashlib,re
import numpy as np
P=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P/'src'))
from phot import rows,RES,DATA,Nodes,Event,U
from scipy.special import logsumexp
from importance import allowed,inclusion
from fetch_data import plan,verify_block

def table(key):return rows(key+'.csv',RES)
def arr(data,key):return np.array([float(r[key]) for r in data])

class Archive(unittest.TestCase):
    def test_cutout_ledger(self):
        ledger={Path(r['file']).name:r for r in table('origins') if r['file'].startswith('data/ztf/cutouts/')}
        self.assertEqual(len(ledger),615)
        self.assertEqual(sum(r['status']=='received' for r in ledger.values()),604)
        self.assertEqual(sum(r['use']=='1' for r in rows('reduction_forced.csv')),491)
        for band,name,n in [('r','raw_contrast',63),('g','raw_paired_g',24)]:
            raw=table(name)
            path=DATA/('images_'+band+'.zip')
            block=plan()[path.name]
            self.assertEqual(len(block),n)
            self.assertEqual(set(block),{r['id']+'.fits' for r in raw})
            if path.is_file():
                verify_block(path,block)
            self.assertTrue(all(r['band']==band for r in raw))
            for key,tol in [('d_flux',.02),('d_error',.01),('d_t_s',.1)]:
                self.assertLess(max(abs(arr(raw,key))),tol)
            target=float(table('contrasts')[0]['delta'] if band=='r' else table('paired')[0]['g'])
            self.assertAlmostEqual(arr(raw,'flux')@arr(raw,'w'),target,delta=.04)
        if (RES/'raw_all.csv').is_file():
            full=table('raw_all')
            self.assertEqual(len(full),491)
            self.assertLess(max(abs(arr(full,'d_flux'))),.02)
    def test_photometric_controls(self):
        self.assertEqual([int(r['n']) for r in table('pair_systematics')],[8]*4)
        by={r['mode']:r for r in table('pair_systematics') if r['band']=='r'}
        self.assertAlmostEqual(float(by['additive']['corrected_residual']),16.25,delta=.03)
        self.assertAlmostEqual(float(by['fractional']['corrected_residual']),14.04,delta=.03)
        self.assertTrue(all(31.<float(r['delta'])<34. for r in table('apertures')))
        one=next(r for r in table('robust_flux') if r['test']=='star_multiplicative_rapid' and r['subtract_errors']=='2')
        self.assertTrue(.5<float(one['max_fraction'])<1.)
        self.assertAlmostEqual(float(one['flux_used_ujy']),8.286,delta=.002)
    def test_spectrum(self):
        data=table('historical_spectrum')
        self.assertEqual(len(data),16)
        url=next(v for v in table('origins') if v['file'].endswith('spectra/sdss.fits'))
        self.assertEqual(url['status'],'received')
        self.assertRegex(url['sha256'],r'^[0-9a-f]{64}$')
        self.assertEqual(plan()['ancillary']['sdss.fits'],url)
        if (DATA/'sdss.fits').is_file():
            self.assertEqual(hashlib.sha256((DATA/'sdss.fits').read_bytes()).hexdigest(),url['sha256'])
        for r in data:
            self.assertLess(float(r['separation_arcsec']),.3)
            self.assertAlmostEqual(float(r['lambda_Llambda'])*float(r['bc'])/float(r['scale_erg_s']),1.,places=8)
        raw=[r for r in data if r['width_A']=='50' and float(r['ebv'])>0]
        np.testing.assert_allclose(arr(raw,'scale_erg_s')/1.e45,[2.419,2.846],atol=.001)
        self.assertTrue((arr(raw,'flux_bound')<1.3).all())
    def test_gaia(self):
        v=table('gaia_refit')
        self.assertEqual(len(v),8)
        self.assertEqual(sum(arr(v,'n')),12)
        self.assertLess(max(abs(arr(v,'delta_seconds'))),.02)
        self.assertLess(max(abs(arr(v,'delta_flux'))),1.e-6)
        p=next(r for r in table('visits') if r['visit']=='35')
        self.assertEqual(int(p['n']),2)
        self.assertAlmostEqual(float(p['flux']),89.19,places=2)
        self.assertAlmostEqual(float(p['error']),1.27,places=2)
        c=table('controls')
        self.assertEqual([(int(r['n']),int(r['sources'])) for r in c],[(602,55),(1343,203)])
        np.testing.assert_allclose(arr(c,'cov95'),[.91766,.96135],atol=1.e-5)
    def test_single_transit(self):
        data=[v for v in table('transit_check') if v['name']=='pspl']
        self.assertEqual(len(data),3)
        full=Event()
        for r in data[1:]:
            ev=Event(rise_transit=r['transit'])
            np.testing.assert_array_equal(full.C[:-1,:-1],ev.C[:-1,:-1])
            np.testing.assert_array_equal(full.y[:-1],ev.y[:-1])
            self.assertEqual(len(ev.gt[len(ev.t)-1][0]),1)
            self.assertAlmostEqual(ev.obs*U,float(r['observed']),places=6)
            self.assertGreater(float(r['dlog']),4)
            self.assertGreater(float(r['shift']),6)
        self.assertAlmostEqual(float(data[0]['dlog']),7.47,delta=.03)
        self.assertRaises(ValueError,Event,rise_transit='other')
    def test_archive(self):
        v=table('covariance_refit')
        self.assertEqual([int(r['n']) for r in v],[686,153,686,686])
        self.assertGreater(min(arr(v,'nearest')),190.)
        self.assertLess(max(abs(arr(v,'reference_cost_minus_refit'))),.001)
        hyper=table('hyper_scores')
        self.assertEqual(len(table('hyper_draws')),256)
        r=hyper[-1]
        self.assertEqual(r['block'],'all')
        self.assertAlmostEqual(float(r['unrelated_updated'])-float(r['pspl_updated']),float(r['d_pspl_updated']),places=7)
        self.assertAlmostEqual(float(r['d_pspl_updated']),7.035,delta=.04)
        self.assertGreater(float(r['archive_ESS']),95.)
        self.assertLess(abs(float(r['d_decay_updated'])),.2)
    def test_smooth(self):
        a=table('smooth_base')+table('smooth_stress')
        d=[abs(float(r['logp'])-float(r['logp_quad'])) for r in a if r['logp_quad']]
        self.assertGreater(len(d),40)
        self.assertLess(max(d),.0005)
        matched=table('matched')
        for spec in ['pl','bb']:
            v=[r for r in matched if r['model']=='pspl' and r['sed']==spec]
            self.assertEqual(len(v),2)
            self.assertLess(np.ptp(arr(v,'delta')),.0005)
        leave=[r for r in table('leave_visit') if r['name']=='pspl']
        self.assertEqual(len(leave),8)
        self.assertEqual(min(leave,key=lambda r:float(r['two_sided']))['visit'],'35')
    def test_particles(self):
        nd=Nodes(Event())
        specs=[('base',651,4),('joint',811,4),('wide',781,3),('widejoint',891,3)]
        for family,start,n in specs:
            for seed in range(start,start+n):
                name=family+'_'+str(seed)
                size=1024 if family.startswith('wide') else 2048
                steps=table('steps_'+name)
                self.assertEqual(float(steps[-1]['beta']),1.)
                self.assertTrue(np.all(np.diff(arr(steps,'beta'))>0))
                self.assertEqual(max(arr(steps,'invalid')),0)
                draws=RES/('smc_'+name+'.npz')
                if not draws.is_file():
                    draws=DATA/'particles'/draws.name
                with np.load(draws,allow_pickle=False) as a:
                    self.assertEqual(float(a['beta']),1.)
                    x,parent=a['x'],a['parent']
                    self.assertEqual(x.shape,(size,8))
                    self.assertEqual(parent.shape,(size,))
                    self.assertTrue(np.all((x>=0.)&(x<=1.)))
                    self.assertTrue(np.all((parent>=0)&(parent<size)))
                    self.assertTrue(np.isfinite(a['ll']).all())
                    self.assertTrue(np.isfinite(a['lnz']).all())
                curves=RES/('curves_'+name+'.npz')
                if not curves.is_file():
                    continue
                with np.load(curves,allow_pickle=False) as c:
                    np.testing.assert_array_equal(c['x'],x)
                    np.testing.assert_array_equal(c['parent'],parent)
                    full=c['full']
                    self.assertEqual(full.shape,(size,503))
                    self.assertTrue(np.isfinite(full).all())
                    self.assertGreater(full.min(),-.0011)
                    np.testing.assert_allclose(nd.collapse(full[:8]),c['baseline'][:8],rtol=1.e-10,atol=1.e-10)
                    self.assertTrue(np.isfinite(c['delta']).all())
                    self.assertTrue((c['ratio']+1.e-12>=c['ratio4']).all())
        for label in ['base','wide']:
            diag=table('bridge_'+label)
            self.assertTrue(np.all((arr(diag,'overlap')>0)&(arr(diag,'overlap')<=1.)))
            self.assertTrue(np.all(np.isfinite(arr(diag,'bridge'))))
    def test_inclusion(self):
        fine=inside=0
        for seed in range(901,913):
            full=RES/('importance_%d.npz'%seed)
            draws=full if full.is_file() else DATA/'particles'/full.name
            with np.load(draws,allow_pickle=False) as d:
                x=d['x'];prob=d['pi'];chosen=d['chosen']
                self.assertEqual(x.shape,(8192,7))
                self.assertEqual(int(d['seed']),seed)
                self.assertTrue(((prob>0)&(prob<=1.)).all())
                self.assertAlmostEqual(prob.sum(),640.,delta=1.e-5)
                actual=np.flatnonzero(np.random.default_rng(seed+645903).random(len(x))<prob)
                np.testing.assert_array_equal(chosen,actual)
                weights=inclusion(d['coarse_t']+d['offset'],d['coarse_j']+d['offset'],x,640)
                np.testing.assert_allclose(weights,prob,atol=1.e-10,rtol=1.e-10)
                self.assertEqual(d['grid'].shape,(161,))
                if full.is_file():
                    self.assertEqual(d['baseline'].shape,(len(chosen),499))
                    self.assertEqual(d['gap'].shape,(len(chosen),161))
                    self.assertTrue(np.isfinite(d['baseline']).all())
                    self.assertTrue(np.isfinite(d['gap']).all())
                fine+=len(chosen)
                inside+=allowed(x[chosen]).sum()
        by={r['family']:r for r in table('importance_scores') if r['block']=='all'}
        self.assertEqual(int(by['base']['n_fine']),inside)
        self.assertEqual(int(by['wide']['n_fine']),fine)
    def test_scores(self):
        self.assertLess(max(arr(table('importance_checks'),'max_diff')),.001)
        forecasts={r['name']:r for r in table('forecasts')}
        self.assertEqual(len(forecasts),8)
        f0=next(r for r in table('smooth_base') if r['name']=='unrelated' and r['case']=='nominal')
        for fam,key in [('base','binary'),('wide','wide_binary')]:
            a=[r for r in table('importance_scores') if r['family']==fam]
            self.assertEqual(len(a),13)
            allrow=a[-1]
            self.assertEqual(allrow['block'],'all')
            self.assertEqual(int(allrow['n_pilot']),12*8192)
            logp=logsumexp(arr(a[:-1],'lnZJ_plus_const'))-logsumexp(arr(a[:-1],'lnZT'))
            self.assertAlmostEqual(float(allrow['logp']),logp,places=7)
            self.assertLess(max(abs(arr(a,'cdf_relative_error'))),.001)
            self.assertLess(max(abs(arr(a,'logp')-arr(a,'check_logp'))),.003)
            self.assertAlmostEqual(float(forecasts[key]['dlog']),float(f0['logp'])-logp,places=7)
            self.assertAlmostEqual(float(forecasts[key]['median']),float(allrow['median']),places=7)
            self.assertGreater(float(allrow['ESS_joint']),30)
        for v in forecasts.values():
            self.assertTrue(float(v['q16'])<float(v['median'])<float(v['q84']))
        self.assertAlmostEqual(float(forecasts['pspl']['dlog']),7.47,places=2)
        self.assertAlmostEqual(float(forecasts['decay']['dlog']),.06,places=2)
    def test_gap(self):
        r=table('gap_example')[0]
        self.assertTrue(float(r['left'])<float(r['t_peak'])<float(r['right']))
        self.assertAlmostEqual(float(r['ratio']),float(r['peak_r_excess'])/float(r['largest_epoch_excess']),places=8)
        self.assertLess(abs(float(r['ratio'])-float(r['ratio_161'])),.001)
        self.assertAlmostEqual(float(r['allowed_flux_v300']),.000636,delta=.00001)
    def test_paper_inputs(self):
        source=P/'manuscript'
        doc='\n'.join((source/x).read_text() for x in ['article.tex','limits.tex'])
        bib=(source/'references.tex').read_text()
        cites=set(k.strip() for block in re.findall(r'\\cite[pt](?:\[[^]]*\])*\{([^}]+)\}',doc) for k in block.split(','))
        keys=re.findall(r'\\bibitem\[[^]]+\]\{([^}]+)\}',bib)
        self.assertEqual(len(keys),len(set(keys)))
        self.assertEqual(cites,set(keys))
        refs=set(re.findall(r'\\ref\{([^}]+)\}',doc))
        self.assertLessEqual(refs,set(re.findall(r'\\label\{([^}]+)\}',doc)))
        graphics=re.findall(r'\\includegraphics\[[^]]+\]\{([^}]+)\}',doc)
        self.assertEqual(len(graphics),4)
        for f in graphics:
            self.assertTrue((P/'figures'/f).read_bytes().startswith(b'%PDF-'))
        self.assertEqual(len((source/'forecasts.tex').read_text().splitlines()),len(table('forecasts')))

if __name__=='__main__':unittest.main()
