"""Independent unit and forward calculations for the optical bound."""
import sys,unittest,json,csv,math
from pathlib import Path
P=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P/'src'))
import numpy as np
import limit
from phot import Event,rows,RES,DATA,Z,U
import thermal as th
import brightness as br
import feasible
from motion_bound import norm_integral

class Physics(unittest.TestCase):
    def test_kernel_area_and_moment(self):
        for p in [1.,1.2,4./3.,1.6]:
            self.assertAlmostEqual(th.J(p)/th.numeric(p),1.,places=11)
        self.assertAlmostEqual(th.J(1.),2*np.pi,places=13)
        self.assertAlmostEqual(th.J(4/3),6.82679349807315,places=12)
        self.assertAlmostEqual(norm_integral([2.,2.],[.3,.7]),th.J(4/3),places=10)
    def test_weighted_peak(self):
        # Limiting cases of coincident and disjoint kernels and translation symmetry.
        pos=np.array([-.3,-.1,.2,.35]);w=np.array([.15,.2,.5,.15])
        a=norm_integral(pos,w)
        self.assertAlmostEqual(a,norm_integral(10.-pos,w),places=9)
        self.assertAlmostEqual(norm_integral(pos*1.e6,w)/th.J(4./3),sum(w**(4/3)),places=8)
        self.assertLess(a,th.J(4/3))
        b=next(v for v in rows('static_map.csv',RES) if float(v['tE'])==23.9)
        self.assertLess(float(b['rel_step']),1.e-7)
        self.assertAlmostEqual(float(b['Fmax_1e48']),5.250329,places=5)
    def test_full_planck_and_dilution(self):
        for b in 'griG':
            t=np.geomspace(3500.,1.e10,37)
            intensity=br.intensity(t,b)
            self.assertTrue(np.all(intensity>0.))
            self.assertTrue(np.all(intensity < th.rj(b)*t))
            self.assertTrue(np.all(br.intensity(t,b,.16,.02)<intensity))
            self.assertTrue(np.all(.01*intensity<=th.rj(b)*t*.01**.25))
        for r in rows('extremizer.csv',RES):
            self.assertAlmostEqual(float(r['reintegrated'])/float(r['L']),1.,places=7)
            self.assertAlmostEqual(float(r['max_RJ'])/th.maxF(float(r['L'])),1.,places=8)
            self.assertLess(float(r['ratio']),1.)
        self.assertGreater(float(r['ratio']),.996)
    def test_independent_SI(self):
        m=limit.measure()
        h=limit.calculate(m['contrast_ujy'])
        self.assertAlmostEqual(h['flux_bound_ujy'],5.54023746958,places=9)
        self.assertAlmostEqual(h['bound_over_observed'],.1462815113,places=9)
        self.assertAlmostEqual(h['required_Liso_erg_s']/th.minL(m['contrast_ujy']),1.,places=10)
        self.assertAlmostEqual(h['required_Liso_erg_s']/1.e51,2.183947758,places=8)
        self.assertAlmostEqual(h['required_M_Dls_Ds_over_Dl_solar_kpc'],25.94840957,places=7)
        d=json.loads((RES/'physical_validation.json').read_text())
        self.assertLess(d['relative_error'],1.e-7)
        self.assertEqual(d['n_band_crosschecks'],482)
        self.assertLess(d['max_delta_response'],1.e-6)
        for band in 'griG':
            r=limit.calculate(21.,mass_solar=1.5,dls_kpc=4.,dl_ratio=.75,band=band)
            self.assertAlmostEqual(r['required_Liso_erg_s']/th.minL(21.,md=8.,band=band),1.,places=10)
        with self.assertRaises(ValueError):limit.calculate(-1.)
        with self.assertRaises(ValueError):limit.calculate(12.,dl_ratio=0)
    def test_scalings_and_foregrounds(self):
        self.assertAlmostEqual(th.minL(3.)/th.minL(1.),81.)
        self.assertAlmostEqual(th.minL(1.,1.)/th.minL(1.,2.),8.)
        self.assertAlmostEqual(th.maxF(16.e48)/th.maxF(1.e48),2.)
        self.assertAlmostEqual(th.minL(th.maxF(3.e48))/3.e48,1.)
        f=limit.measure()['contrast_ujy']
        self.assertAlmostEqual(th.vmin(f,1.e48,23.9),1514.92,places=2)
        self.assertAlmostEqual(br.invert(f),4835280.37,places=2)
        self.assertGreater(th.minL(f,host=.1),th.minL(f))
        r=next(v for v in rows('locations.csv',RES) if v['case']=='delta' and
            float(v['v'])==300 and float(v['tE'])==23.9 and float(v['L'])==1.e48)
        self.assertAlmostEqual(float(r['zmax']),.079,places=3)
    def test_compact_support(self):
        for r in [2.56e11,1.e13,3.e15]:
            f=feasible.compact_flux(r,1e48)
            self.assertAlmostEqual(feasible.min_source(f,1.e48)/r,1.,places=12)
            self.assertAlmostEqual(feasible.disk_lum(f,r)/1.e48,1.,places=12)
        m=next(x for x in rows('reported_disks.csv',RES) if x['stage']=='train' and x['name']=='table_binary')
        self.assertAlmostEqual(float(m['R'])/1.e11,2.5601744,places=6)
        self.assertLess(float(m['maxFlux1e48']),.00086)
        self.assertGreater(float(m['flux05']),2.8)

class Measurements(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ev=Event()
    def test_timeline(self):
        ev=self.ev
        self.assertEqual([np.count_nonzero(ev.b==b) for b in 'griG'],[229,230,32,8])
        self.assertEqual([len(ev.gt),sum(len(x[0]) for x in ev.gt.values())],[8,12])
        self.assertEqual(ev.ids[-1],'35')
        self.assertEqual(len(set(ev.ids)),len(ev.ids))
        self.assertAlmostEqual(ev.flux[-1]*U,89.1899501,places=6)
        self.assertAlmostEqual(ev.e[-1]*U,1.27246269,places=7)
        self.assertAlmostEqual(ev.t[-1],31.66081837,places=7)
        self.assertEqual(len(ev.gt[len(ev.t)-1][0]),2)
        for v in rows('gaia_refit.csv',RES):
            self.assertLess(abs(float(v['delta_seconds'])),.02)
        for v in rows('filters.csv',RES):
            self.assertLess(abs(float(v['fractional_delta'])),.0001)
    def test_weight_balance(self):
        ev=self.ev
        fields=np.array([r['field'] for r in rows('forced.csv')])
        for b in 'rg':
            c,w=br.contrast(ev,b)
            self.assertAlmostEqual(w.sum(),0.,places=12)
            self.assertAlmostEqual(abs(w).sum(),2.,places=12)
            self.assertAlmostEqual(w@ev.cal@w,0.,places=12)
            for k in np.unique(fields):
                self.assertAlmostEqual(w[fields==k].sum(),0.,places=12)
            self.assertAlmostEqual(c['delta'],limit.measure(b)['contrast_ujy'],places=8)
            self.assertAlmostEqual(c['sigma'],limit.measure(b)['sd_ujy'],places=8)
            self.assertAlmostEqual(c['sigma']**2,c['measurement']**2+c['continuum']**2,places=9)
            if b=='r':
                self.assertEqual((c['n_peak'],c['n_base']),(4,59))
                self.assertAlmostEqual(c['delta'],37.87380524,places=7)
                self.assertAlmostEqual(c['sigma'],4.4034459,places=7)
    def test_reductions(self):
        raw=rows('raw_contrast.csv',RES)
        self.assertEqual(len(raw),63)
        self.assertLess(max(abs(float(v['d_flux'])) for v in raw),.02)
        self.assertAlmostEqual(sum(float(v['w'])*float(v['flux']) for v in raw),37.874,places=2)
        for key in ['difference','catalog']:
            self.assertTrue(35.5<br.contrast(Event(key),'r')[0]['delta']<38.)
        self.assertTrue(all(31.<float(v['delta'])<34. for v in rows('apertures.csv',RES)))
        self.assertTrue(all(float(v['reduction'])>36. for v in rows('omit_peak.csv',RES) if v['band']=='r'))
        k=rows('field_check.csv',RES)
        self.assertEqual([int(v['n']) for v in k],[8,8,7,7])
        self.assertTrue(all(35.8<float(v['target'])<39. for v in k))
        self.assertAlmostEqual(float(rows('comparison.csv',RES)[0]['corrected']),31.2111,places=3)
    def test_input_receipts(self):
        import hashlib,zipfile
        orig=rows('origins.csv',RES)
        good=[v for v in orig if v['status']=='received']
        self.assertEqual(sum(v['status']=='HTTP_404' for v in orig),19)
        self.assertEqual(len(good),1594)
        cut=[v for v in good if v['contrast']=='1']
        weights={v['id']+'.fits' for v in rows('weights.csv',RES) if v['band']=='r'}
        self.assertEqual(len(cut),63)
        self.assertEqual({Path(row['file']).name for row in cut},weights)
        if (DATA/'images_r.zip').is_file():
            with zipfile.ZipFile(DATA/'images_r.zip') as z:
                self.assertEqual(len(z.namelist()),len(cut))
                for row in cut:
                    self.assertEqual(hashlib.sha256(z.read(Path(row['file']).name)).hexdigest(),row['sha256'])
        for v in good:
            name=Path(v['file']).name
            p=DATA/('filters' if '/filters/' in v['file'] else '')/name
            if p.exists():self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),v['sha256'])

if __name__=='__main__':unittest.main()
