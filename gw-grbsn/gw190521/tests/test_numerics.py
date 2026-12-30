"""Check the conditioning, amplitude integrals and numerical methods."""
import unittest,sys
from pathlib import Path
from unittest.mock import patch
P=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P/'src'))
import numpy as np
from scipy.integrate import quad
from scipy.special import logsumexp,ndtr,softmax
from scipy.stats import norm
from scipy.linalg import cho_factor,cho_solve
import phot,binaries,bridge,importance,importance_report
import prediction as pr
import shapes_local as sh
from phot import Event,Nodes,integrate,U,RES,rows
import continuum

class Likelihood(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ev=Event()
        cls.nd=Nodes(cls.ev)
    def test_amplitude_integral(self):
        for q,z,cap,sd,lo in [(0.,0.,1.1,np.inf,0.),(330.,-12.,1.1,np.inf,0.),
                (440.,510.,1.1,np.inf,0.),(150.,100.,1.1,np.inf,.55),
                (110.,35.,np.inf,.5,0.),(35.,30.,1.1,.5,0.),(440.,-66.,1.1,.5,0.)]:
            est,m,s=integrate(q,z,cap,sd,lo)
            prior=(lambda t:1/(cap-lo)) if np.isinf(sd) else (lambda t:norm.pdf(t/ss)/ss/(ndtr(cap/ss)-.5))
            ss=sd
            pivot=np.clip(m,lo,cap)
            mx=z*pivot-.5*q*pivot*pivot
            val=quad(lambda t:np.exp(z*t-.5*q*t*t-mx)*prior(t),lo,cap,epsabs=1.e-12)[0]
            self.assertAlmostEqual(est,mx+np.log(val),places=9)
    def test_schur_complement(self):
        ev=self.ev
        h,d=sh.shape(self.nd,'pspl',np.array([[.635,.67,.42,.13],[.65,.34,.55,.53]]))
        pp=pr.sufficient(self.nd,h)
        for eta in [.58,1.,1.36]:
            g=h.copy();g[:,ev.m:]*=eta
            q,z,k=pr.parameters(pp,eta)
            for x,y in zip((q,z,k),self.nd.stat(g,False)):
                np.testing.assert_allclose(x,y,rtol=2.e-11,atol=1.e-10)
            Q=cho_factor(ev.C)
            np.testing.assert_allclose(np.sum(g*cho_solve(Q,g.T).T,axis=1),q+k*k,rtol=1.e-10)
            np.testing.assert_allclose(g@cho_solve(Q,ev.y),z+k*ev.Y,rtol=1.e-10)
            # Independent normalized density from two full Gaussian marginal likelihoods.
            def full(C,y,g):
                L=cho_factor(C)
                u=cho_solve(L,g)
                a=integrate(u@g,u@y,1.10)[0]
                return a-.5*y@cho_solve(L,y)-np.log(np.diag(L[0])).sum()-.5*len(y)*np.log(2*np.pi)
            pred=pr.posterior(ev,dict(**pp,cap=d['cap']),eta)[1]
            for f,v in zip(g,pred):
                raw=full(ev.C,ev.y,f)-full(ev.C[:-1,:-1],ev.y[:-1],f[:-1])-np.log(U)
                self.assertAlmostEqual(raw,v,places=7)
    def test_no_conditioning_on_visit_35(self):
        fetch=phot.rows
        def changed(name,*args):
            rows=fetch(name,*args)
            if name=='forced.csv':rows[-1]['value']=str(float(rows[-1]['value'])+.2)
            return rows
        with patch.object(phot,'rows',changed):
            ev=phot.Event()
        self.assertGreater(ev.obs-self.ev.obs,.19)
        self.assertAlmostEqual(ev.zero,self.ev.zero,places=11)
        self.assertAlmostEqual(ev.sd,self.ev.sd,places=11)
        np.testing.assert_allclose(ev.z,self.ev.z)
        x=np.array([[.6,.54,.72,.49]])
        h,d=sh.shape(self.nd,'pspl',x)
        h2,d2=sh.shape(Nodes(ev),'pspl',x)
        one=pr.posterior(self.ev,dict(**d,**pr.sufficient(self.nd,h)))
        two=pr.posterior(ev,dict(**d2,**pr.sufficient(Nodes(ev),h2)))
        self.assertAlmostEqual(one[0][0],two[0][0],places=10)
        self.assertGreater(abs(one[1][0]-two[1][0]),.5)
    def test_transit_averaging(self):
        ev=self.ev;nd=self.nd
        self.assertEqual(len(nd.t),503)
        x=(nd.t/10.)**2
        out=nd.collapse(x[None,:])[0]
        np.testing.assert_allclose(out[:ev.m],x[:ev.m])
        for j,(t,w) in ev.gt.items():
            self.assertAlmostEqual(out[j],w@((t/10.)**2),places=10)
    def test_band_projection(self):
        for lv in (0,1):
            nd=Nodes(self.ev,lv)
            H=np.random.default_rng(9).random((8,len(nd.bi)))
            q,z,k=importance.tensor(nd,H)
            c=np.array([1.2,1.,.92,1.41])
            direct=nd.stat(H*c[nd.bi],False)
            for x,y in zip((q@np.outer(c,c).ravel(),z@c,k@c),direct):
                np.testing.assert_allclose(x,y,rtol=2.e-11,atol=1.e-10)
            if lv:
                extra=self.nd.stat((H*c[nd.bi])[:,nd.labels],False)
                for x,y in zip(extra,direct):np.testing.assert_allclose(x,y,rtol=1.e-10,atol=1.e-10)
    def test_response_grids(self):
        for key in ('bb','bbdust','pl'):
            p=phot.grid(key)
            self.assertTrue(np.all(np.diff(p[0])>0.))
            np.testing.assert_allclose(p[2],1.,atol=1.e-12)
        mb=sh.mass()
        self.assertTrue(np.all(np.diff(mb[0])>0))
        self.assertTrue(np.all(np.diff(mb[1])>=0))
        self.assertAlmostEqual(np.interp(.5,*mb),149.,delta=2.)
    def test_photon_escape(self):
        for b in [.03,.6,4.,20.,45.]:
            for y in [.01,.4,2.,3.,8.]:
                val=sh.convolved(np.array([y]),np.array([b]))[0]
                direct=quad(lambda u:np.sqrt(2/np.pi)*u**2*np.exp(-u*u/2-b*(y-u)),0,y,epsabs=1.e-13)[0]
                self.assertAlmostEqual(val,direct,delta=1.e-10)
        t=np.linspace(-2.,240.,5000)
        h,pk,_=sh.shock_kernel(t,np.array([0.]),np.array([33.]),np.array([7.]),'exponential')
        self.assertAlmostEqual(h.max(),1.,delta=.0001)
        self.assertTrue(np.all(h[0,t<=0]==0.))
        self.assertAlmostEqual(t[h[0].argmax()],pk[0],delta=.03)
    def test_normalized_bridge(self):
        w=np.array([.08,.22,.7])
        ell=np.array([.002,.1,.57])
        r=w@ell
        post=w*ell/r
        b,overlap=bridge.balance(np.log(ell),np.log(ell),w,post)
        self.assertAlmostEqual(np.exp(b),r,places=11)
        self.assertTrue(0<overlap<1)
        b,o=bridge.balance(np.log(ell),np.log(ell),w,post)
        self.assertAlmostEqual(b,np.log(r),places=11)
    def test_mixture_geometry_and_sampling(self):
        x=np.random.default_rng(32).random((50,7))
        p=importance.wide_unit(x)
        self.assertTrue(importance.allowed(p).all())
        np.testing.assert_allclose(binaries.physical(x),binaries.physical(p,True),rtol=1.e-10)
        t=np.linspace(-45.,.0,50)
        pi=importance.inclusion(t,t[::-1],p,18)
        self.assertTrue(np.all((pi>0)&(pi<=1)))
        self.assertAlmostEqual(pi.sum(),18.,places=8)
        h=np.random.default_rng(64).normal(97.,3.,2000)
        s=np.full_like(h,1.92)
        w=softmax((h-93.)/2.)
        a,b,p=importance_report.compress_mu(h,s,w)
        self.assertAlmostEqual(p.sum(),w.sum(),places=12)
        self.assertAlmostEqual(a@p,h@w,places=10)
    def test_covariance_gradient(self):
        arc=continuum.Archive(before=True)
        x=continuum.CENTER
        actual=arc.objective(x)[1]
        d=2.e-5
        for j,u in enumerate(np.eye(5)*d):
            ref=(arc.objective(x+u,False)-arc.objective(x-u,False))/(2*d)
            self.assertAlmostEqual(ref,actual[j],delta=1.e-5)

if __name__=='__main__':unittest.main()
