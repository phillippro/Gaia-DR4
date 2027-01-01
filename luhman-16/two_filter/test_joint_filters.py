"""Numerical and sampling checks. Requires the prepared private inputs."""
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from dense_check import Dense, prediction, jacobian, template
from model import (AMP, BENCH, LL, MODELS, TARGET, VAR, Injection, evaluate,
                   geometry, groups, initialise, join, noise, survey, wave)


class TestJointFilters(unittest.TestCase):
    def test_layout(self):
        d = join()
        self.assertEqual(d['ng'],155)
        self.assertEqual(len(d['rows']),203)
        self.assertEqual(len(d['raw']),1432)
        self.assertEqual(len(np.unique(groups(d,True))),46+12)
        self.assertEqual(len(join(clean=True)['rows']),106+48)
        self.assertEqual(len(join(omit=(4,))['rows']),199)
        assert_array_equal(d['peer'][d['peer']],np.arange(203))
        assert_array_equal(np.bincount(d['raw'][:,0].astype(int))[155:],
                           np.tile([2,2,1,1],12))
        with self.assertRaises(ValueError):
            join(omit=(14,))

    def test_injections(self):
        d = initialise(join())
        self.assertAlmostEqual(d['leverage'].sum(),d['np'],places=6)
        g = geometry(99,7,5)
        for law in ('grouped','mixture'):
            y,signs = noise(d,law,99,7,5)
            assert_array_equal(signs[:,155:],np.repeat(signs[:,155::4],4,axis=1))
            assert_array_equal(signs[:,d['peer']],signs)
            out = []
            for h in (0,1):
                inj = Injection(d,g,signs,h,TARGET)
                assert_allclose(inj.add(y,0.),y,atol=1.e-9,rtol=0.)
                delta = (inj.add(y,BENCH)-y)/(BENCH*inj.alpha)
                assert_allclose(delta[:,d['rows'][:,0]==1-h],0.)
                out.append(delta[:,155:])
            assert_allclose(out[0],-out[1],atol=1.e-10)
            self.assertGreater(np.std(out[0]),.2)

    def test_dense_likelihood(self):
        for kw in MODELS.values():
            d = join(**kw)
            p = d['starts'][0].copy()
            p[AMP] = [.2,.3,-.3,.04]
            p[VAR] = [.25,.09,.81,.06,.13,.04 if d['shared'] else 0.]
            if d['drift']:
                p[17:21] = [.21,-.03,.8,.29]
            X = wave(d,0)
            assert_allclose(X,template(d,0,TARGET),atol=2.e-13)
            state,z,score = evaluate(d,p,design=X,tol=0.)
            b = p[:d['np']]
            r = d['y']-prediction(d,b)-X@p[AMP]
            assert_allclose(z[:,0],r,atol=1.e-9,rtol=0.)
            assert_allclose(z[:,4:],jacobian(d,b),atol=1.e-9,rtol=1.e-10)
            ll,W,v,pr = Dense(d).evaluate(r,p[VAR],True)
            compiled = np.diag(z[:,1])
            compiled[np.arange(len(r)),d['peer']] += z[:,2]
            assert_allclose(W,compiled,atol=2.e-8)
            assert_allclose(pr,z[:,3],atol=2.e-9)
            assert_allclose(score,v,atol=1.e-7)
            self.assertAlmostEqual(ll,state[LL],places=6)
            if not d['shared']:
                assert_allclose(z[d['ng']:,2],0.)

    def test_fixed_mass_geometry(self):
        from physical_check import Objective, orientation, physical
        angles = np.array([1.37,.28,-.41])
        d = initialise(join(drift=True,rho=.5))
        for h in (0,1):
            a = physical(d['solution'],h)[0]
            b = orientation(angles)[0]
            assert_allclose(np.linalg.svd(b.reshape(2,2),compute_uv=False),[1.,.41])
            raw = d['raw']
            X = wave(d,h)
            obj = Objective(d,h)
            x = obj.start(angles,True)
            val,g,p,z = obj.evaluate(x)
            step = 2.e-5*np.eye(len(g))
            fd = np.array([(obj.evaluate(x+dx)[0]-obj.evaluate(x-dx)[0])/4.e-5 for dx in step])
            assert_allclose(g,fd,atol=2.e-5,rtol=2.e-5)
            assert_allclose(p[AMP],b*a)
            assert_allclose(d['y']-z[:,0]-X@p[AMP],prediction(d,p[:d['np']]),atol=1.e-9)
            from model import displacement, YEAR
            unit = displacement(raw,np.r_[angles,0.][None,:],TARGET)[0]
            c = 2*np.pi*YEAR*raw[:,1]/TARGET
            raw_design = np.array([raw[:,2]*np.cos(c),raw[:,2]*np.sin(c),
                                   raw[:,3]*np.cos(c),raw[:,3]*np.sin(c)]).T
            assert_allclose(raw_design@b,unit,atol=2.e-12)

    def test_two_host_scan(self):
        for variant in ('joint','combined','clean'):
            d = initialise(join(**MODELS[variant]))
            y = d['y']
            r = survey(d,y,screen=True)
            states = r['states'][0]
            _,z,_ = evaluate(d,states[0],tol=0.)
            _,W,_,_ = Dense(d).evaluate(z[:,0],states[0,VAR],True)
            C = np.linalg.cholesky(W).T
            J = C@z[:,4:]
            b = C@z[:,0]

            def ss(M):
                return np.sum((b-M@np.linalg.lstsq(M,b,rcond=None)[0])**2)

            base = ss(J)
            for host in (0,1):
                for k in (0,1,21,100,400,-1):
                    X = template(d,host,1./r['frequency'][k])
                    actual = base-ss(np.column_stack((J,C@X)))
                    self.assertAlmostEqual(actual,r['screen'][0,host,k],places=6)
                fit = evaluate(d,states[1+host],design=wave(d,host))[0]
                self.assertLess(abs(fit[LL]-states[1+host,LL]),2.e-5)
            self.assertAlmostEqual(2*(states[3,LL]-states[0,LL]),r['peaks'][0,:,:,2].max())
            assert_allclose(survey(d,y,keep=0)['states'][0,:3],states[:3],atol=1.e-10)


if __name__=='__main__':
    unittest.main()
