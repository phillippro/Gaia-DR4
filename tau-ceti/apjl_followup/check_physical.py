"""Numerical checks for the common-orbit solver."""
from physical import *
from kepler import pal,unit_rv,constants
from scipy.optimize._numdiff import approx_derivative
def run():
    rng=np.random.default_rng(873)
    v=out('orbits')
    t=rng.uniform(-11000.,1200.,90)
    X=rng.normal(size=(len(t),2))
    emax=0.
    for r in v.itertuples():
        p=ephemeris(r)
        B=dynamical(t,p,r.plx,True)
        S=sky_matrix(dynamical(t,p,r.plx,False),X)
        np.testing.assert_allclose(S,pal(t,X,r.P,r.e,r.t0),atol=1e-10)
        for sign in [-1,1]:
            q=nominal(r,sign)
            h,x=locate(q)
            D=basis(*x,h,False)
            np.testing.assert_allclose(q,D@np.linalg.lstsq(D,q,rcond=None)[0],atol=1.e-9)
            z=angles(q,r.P,r.e,r.plx)
            np.testing.assert_allclose(q[:4],constants(r))
            np.testing.assert_allclose(z['K'],r.K,atol=1.e-7)
            np.testing.assert_allclose(B@q[4:],sign*r.K*unit_rv(t+EPOCH,r),atol=1.e-6)
            for vel in [True,False]:
                a,b=dynamical(t,p,r.plx,vel,True)
                fd=approx_derivative(lambda p:dynamical(t,p,r.plx,vel).ravel(),p,abs_step=[.00001,1.e-6,1.e-6])
                err=np.linalg.norm(np.array(b).reshape(3,-1).T-fd)/np.linalg.norm(fd)
                emax=max(emax,err)
                assert err<4.e-6
            mat=np.zeros((2*len(t),6))
            mat[:len(t),:4]=S;mat[len(t):,4:]=B
            y=mat@q
            recovered,info=best_fixed(mat,y,r)
            np.testing.assert_allclose(recovered,q,rtol=1.e-6,atol=1.e-5)
            proj=Profile(compress(mat,y),h)
            xi=rng.normal(size=2)
            A=proj.jacobian(xi)
            G=approx_derivative(proj.residual,xi)
            assert np.linalg.norm(A-G)/np.linalg.norm(G)<2.e-6
    print('all nominal RV and sky conventions, plane derivatives, and exact joint recovery passed',2*len(v),'orbits, max derivative error',emax)
if __name__=='__main__':run()

