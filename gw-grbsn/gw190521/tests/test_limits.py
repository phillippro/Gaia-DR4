"""Checks on the binary shear and paired-band inequalities, with no lens solver."""
from pathlib import Path
import sys,unittest
import numpy as np
from scipy.integrate import quad
P=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P/'src'))
import binary_bound as bb
import paired as pc
from phot import RES,rows,Event,U
from brightness import intensity,radius,DA
from thermal import J,rj

class Bounds(unittest.TestCase):
    def test_binary_residues(self):
        # Evaluate via the local Laurent coefficient and directly as a rational function.
        for q in [1.e-5,.002,.11,.99,1.,2.,100.]:
            for s in [.23,1.,2.,9.]:
                m,n,p,r=bb.geometry(q,s)
                self.assertLessEqual(np.abs(r).sum(),5/6+1.e-14)
                self.assertAlmostEqual(abs(np.sum(r)+.5),0.,places=13)
                x=p[2:];S,dS=bb.shear(x,s,m,n)
                d2=6*(m/x**4+n/(x-s)**4)
                np.testing.assert_allclose(S*S/d2,r[2:],rtol=1.e-10)
                np.testing.assert_allclose(s**3*dS,0.,atol=2.e-10)
                self.assertLess(bb.residue_error(q,s),1.e-10)
        v=np.array([sum(abs(bb.geometry(q,1.)[3])) for q in np.geomspace(1.e-9,1.,51)])
        self.assertTrue((np.diff(v)>0).all())
        self.assertAlmostEqual(v[-1],5/6,places=12)

    def test_area_layer_integration(self):
        t=.125
        # Evaluate the unapproximated upper integral (u=t^(1/6)).
        raw=quad(lambda u:2*bb.area_bound(u**6)/u**3,0.,t**(1/6))[0]
        exact=5**(1/3)*(2*np.pi/t**(1/3)+raw)
        self.assertLess(exact,bb.residue_bound(t))
        self.assertLess(bb.residue_bound(t),57.59)
        for r in rows('binary_integrals.csv',RES):
            self.assertLess(float(r['area']),float(r['area_bound']))
            self.assertLess(float(r['integral_abs_H']),float(r['int_H_bound']))
            self.assertLess(abs(float(r['relative_error'])),.04)
        self.assertEqual(len(rows('binary_integrals.csv',RES)),7)

    def test_magnification_excess(self):
        # Subtract a minimum. A generic random example need not be a realizable lens.
        rng=np.random.default_rng(17)
        mu=np.exp(6*rng.normal(size=(5000,5)))
        mu[:,0]+=1
        x=mu.copy();x[:,0]-=1
        for h in [.125,.5,.95]:
            upper=5**(1/3)*(x.sum(axis=1)*h**(-1/3)+
                         (mu*np.maximum(0.,mu**(1/3)-h**(-1/3))).sum(axis=1))
            self.assertTrue(np.all(x.sum(axis=1)**(4/3)<=upper*(1+1.e-13)))

    def test_two_bands(self):
        t=np.geomspace(900.,1.e9,143)
        solid=2*np.pi*(radius()/DA)**2*1.e29
        for host in [0.,.1,.4,.63]:
            eta,dr,dg=pc.coeff(host)
            g,r=[intensity(t,k,host,pc.MW) for k in 'gr']
            a=(r-eta*g)*solid
            self.assertGreaterEqual(a.min(),0.)
            self.assertLessEqual(a.max(),dg-dr)
            self.assertAlmostEqual(a[-1]/(dg-dr),1.,delta=3.e-5)
            # For dilution independent of frequency within a patch, multiply by f.
            for f in [.01,.8,1.]:
                self.assertLessEqual((a*f).max(),dg-dr)
            for k,y,deficit in [('r',r,dr),('g',g,dg/eta)]:
                dx=(rj(k,host,pc.MW)*t-y)*solid
                self.assertTrue(np.all((dx>=0.)&(dx<=deficit)))
        self.assertAlmostEqual(sum(pc.coeff()[1:]),.29435216573,places=9)

    def test_filter_order(self):
        rec=rows('response_order.csv',RES)
        self.assertEqual(len(rec),144)
        self.assertEqual({r['grid'] for r in rec},{'grid','SVO'})
        self.assertGreater(min(float(r['cdf_margin']) for r in rec),.99)
        self.assertLess(max(abs(float(r['upper_frac'])) for r in rec),.001)
        for h in np.linspace(0,1.5,31):
            g,r=pc.W[1:3]*pc.NU**2*pc.atten(pc.wave/(1+pc.Z),h)*pc.atten(pc.wave,pc.MW)
            # Independent full CDF check including both ends.
            self.assertTrue(np.all(g.cumsum()/g.sum()>=r.cumsum()/r.sum()-3.e-15))
            with self.assertRaises(ValueError):
                pc.check_order(pc.wave,r,pc.wave,g)
        p=rows('paired.csv',RES)[0]
        self.assertAlmostEqual(float(p['simultaneous_upper']),.043699617835,places=10)
        self.assertAlmostEqual(float(p['unordered_upper']),.29435216573,places=9)

    def test_translation(self):
        def kernel(u):
            a=u*np.sqrt(u*u+4)
            return 4/(a*(u*u+2+a))
        rng=np.random.default_rng(2)
        u=np.exp(rng.uniform(-15,12,size=20000))
        for d in [.0003,.003,.13,1.,15.]:
            v=np.abs(u+d*np.exp(2j*np.pi*rng.random(len(u))))
            self.assertTrue(np.all(kernel(u)-kernel(v)<=d/(u*(u+d))*(1+1.e-10)))
            # Independent log-radius integration, including the polar angle.
            def f(t):
                r=np.exp(t)
                return 2*np.pi*r*r*(d/(r*(r+d)))**(4/3)
            val=quad(f,-110.,110.,epsabs=1.e-10)[0]
            self.assertAlmostEqual(val/(pc.D43*d**(2/3)),1.,places=9)
    def test_measured_residual_and_bounds(self):
        ev=Event()
        data=[r for r in rows('color_pairs.csv',RES) if r['dataset']=='base']
        p=rows('paired.csv',RES)[0]
        w=np.zeros_like(ev.t)
        lag=0.;eta=pc.coeff()[0]
        for r in data:
            i,j=[np.where(ev.ids==r[k+'_id'])[0].item() for k in 'rg']
            self.assertEqual((ev.b[i],ev.b[j]),('r','g'))
            self.assertEqual(w[i],0.)
            self.assertEqual(w[j],0.)
            w[i]=float(r['weight']);w[j]=-eta*w[i]
            dt=abs(ev.t[i]-ev.t[j])
            self.assertLessEqual(dt,1./24.)
            lag+=abs(w[i])*np.sqrt(dt)
        self.assertEqual(np.count_nonzero(w),48)
        self.assertAlmostEqual(w@ev.cal@w,0.,places=10)
        self.assertAlmostEqual(w@ev.flux*U,float(p['residual']),places=7)
        self.assertAlmostEqual(np.sqrt(w@ev.C@w)*U,float(p['sigma']),places=7)
        baseline=pc.coeff()[2]-pc.coeff()[1]
        add=pc.maxF(1.e48,band='g',mw=pc.MW)*eta*(pc.D43/J(4/3))**.75*lag/np.sqrt(23.9)
        self.assertAlmostEqual(baseline+add,float(p['cap_23p9']),places=8)
        self.assertAlmostEqual(float(p['cap_23p9']),.5689566,places=5)

if __name__=='__main__':unittest.main()
