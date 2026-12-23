"""Offline regression tests on the frozen Gaia transit and RV inputs."""
import unittest
from model import *
from numpy.testing import assert_allclose as check
from scipy.integrate import quad
from compare import epoch_rv

class Physical(unittest.TestCase):
    def setUp(self):
        self.rng=np.random.default_rng(102)
    def test_inputs_and_kepler(self):
        for star,amounts in [(12,(60,39)),(17,(163,66))]:
            m=Model(star,'L')
            self.assertEqual((m.n,len(m.v)),amounts)
        x=self.rng.uniform(-90,90,5000)
        e=self.rng.uniform(0,.85,len(x))
        E=solve(x,e)
        check(E-e*np.sin(E),x,atol=1.e-12)
    def test_rv_derivative_and_photocentre(self):
        el=elements(self.rng.random((120,7)))
        A,B,N=basis(el)
        check(np.sum(A*B,axis=0),0.,atol=1.e-12)
        check(np.linalg.norm(N,axis=1),1.,atol=1.e-12)
        a,b=geometry(el,1.1)
        def pos(t):
            E=solve(el[3]+TWOPI*t/el[0],el[2])
            return a*b*(A[2]*(np.cos(E)-el[2])+B[2]*np.sqrt(1-el[2]**2)*np.sin(E))
        t=.8;dt=2.e-5
        al,v=tracks(el,1.1,b,np.array([0.,t]),1,np.ones(1),np.zeros(1))
        check(al,0.,atol=1.e-12)
        check(v[:,0],(pos(t+dt)-pos(t-dt))*G_AU/(2*dt),atol=5.e-8)
        mo=Model(12,'H','ms')
        u=self.rng.random((24,mo.ndim))
        check(epoch_rv(mo,u,mo.tr),mo.motion(u)[1],atol=3.e-12)
    def test_hierarchy(self):
        x=np.zeros((2,7))
        inn=elements(x,True)
        x[1,0]=1.
        out=elements(x)
        h=hierarchy(inn,out,np.ones(2))
        self.assertTrue(h[0]<1<h[1])
    def test_rv_projection(self):
        m=Model(12,'L')
        pred=self.rng.normal(size=len(m.v));r=m.v-pred
        for mode in ('base','free'):
            m.setup_rv(mode)
            fl=np.array([{'APOGEE':.15,'GaiaRVS':.3,'RAVE':1.}[k] for k in m.ins])
            for k in (1,17,23):
                var=m.err**2+fl**2+m.jit[k]**2
                if mode=='base':
                    X=np.c_[np.ones(len(m.v)),m.ins=='APOGEE',m.ins=='RAVE']
                    J=np.diag([0.,4.,1.]);norm=np.log(.5)
                else:
                    X=m.T;J=np.zeros((3,3));norm=0.
                H=X.T@(X/var[:,None])+J
                coef=np.linalg.solve(H,X.T@(r/var))
                value=-.5*(((r-X@coef)**2/var).sum()+coef@J@coef+np.log(var).sum()+np.linalg.slogdet(H)[1])-norm-np.log(len(m.jit))
                check(m.spec(pred[None])[0,k],value,atol=3.e-10)
    def test_astrometric_marginal(self):
        m=Model(12,'L')
        # Compare differences with dense GLS and explicit scale quadrature.
        s=json.load(gzip.open(ROOT/'epoch.json.gz','rt'))[IDS[12]]
        e=s['epochs'];t=m.t;p=np.array(e['psi']);sig=np.array(e['ast_err'])*s['summary']['k']
        ref={int(x['transit_id']):float(x['T_mas']) for x in rows('common_mode.csv') if x['source_id']==IDS[12]}
        X=np.c_[m.sn,m.cs,t*m.sn,t*m.cs,np.sin(3*p),np.cos(3*p),[ref[i] for i in e['transit_id']]]
        grp=np.cumsum(np.r_[0,np.diff(t)>.30/DAYS])
        C=.75*np.diag(sig**2)+.25*(grp[:,None]==grp[None,:])*np.outer(sig,sig)
        W=np.linalg.inv(C)
        al=self.rng.normal(0,.05,(4,len(t)));A,pl,chi,se=m.astro(al)
        refval=[]
        for i,line in enumerate(al):
            D=np.c_[X,m.f+line];H=D.T@W@D;c=np.linalg.solve(H,D.T@W@m.y)
            r=m.y-D@c
            check(c[-1],pl[i],atol=2.e-10);check(r@W@r,chi[i],atol=1.e-8)
            f=lambda z:-m.nu*z-.5*chi[i]*np.exp(-2*z)
            peak=f(np.log(np.clip(np.sqrt(chi[i]/m.nu),.6,10.)))
            refval.append(peak+np.log(quad(lambda z:np.exp(f(z)-peak),np.log(.6),np.log(10.))[0])-.5*np.linalg.slogdet(H)[1])
        check(A-A[0],np.array(refval)-refval[0],atol=1.e-8)
if __name__=='__main__':unittest.main()
