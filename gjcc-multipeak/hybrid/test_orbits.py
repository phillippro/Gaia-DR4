"""Independent AL checks. Run python -B hybrid/test_orbits.py from the project root."""
import numpy as np
from orbits import refine,FIELDS
def baseline(a,b):
    time,psi,pf=a.T[:3]
    s,c=np.sin(psi),np.cos(psi)
    B=np.column_stack([s,c,time*s,time*c,pf])
    if b:
        B=np.column_stack([B,np.cos(3*psi),np.sin(3*psi),np.cos(5*psi),np.sin(5*psi)])
    return B
def kepler(a,period,e,m0):
    # Conventional eccentric anomaly and TI ellipse, independent of the C++ parametrisation.
    t,psi=a.T[:2];s,c=np.sin(psi),np.cos(psi)
    M=(t*365.25*2*np.pi/period+m0)%(2*np.pi)
    E=np.full_like(M,np.pi)
    for _ in range(20):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    np.testing.assert_allclose(E-e*np.sin(E),M,atol=1.e-11)
    x=np.cos(E)-e;y=np.sin(E)*np.sqrt(1-e**2)
    return np.column_stack([s*x,c*x,s*y,c*y])
def fit(P,Y):
    return Y-P@np.linalg.lstsq(P,Y,rcond=None)[0]
def press(P,Y,g):
    ans=0.
    for j in np.unique(g):
        keep=g!=j
        coeff=np.linalg.lstsq(P[keep],Y[keep],rcond=None)[0]
        ans+=np.linalg.norm(Y[~keep]-P[~keep]@coeff)**2
    return ans
def test():
    rng=np.random.default_rng(6290001)
    t=np.arange(-2.3,2.5,.052)
    t=np.sort(np.r_[t,t[:20]+.001,t[:1]+np.arange(2,16)*.0002])
    n=len(t)
    a=np.column_stack([t,rng.uniform(0.,2*np.pi,n),rng.uniform(-1.,1.,n),rng.uniform(.03,.08,n),np.zeros(n)])
    gr=np.r_[0,np.cumsum(np.diff(t)*365.25>4.)]
    true=np.array([121.,561.,1250.,800.])
    ecc=np.array([.25,.55,.82,.65])
    phase=np.array([2.3,3.5,1.26,4.57])
    Y=[]
    for i,p in enumerate(true):
        y=baseline(a,i==3)@np.array([2.,-.2,.03,2.,5.,.4,-.3,.4,.1][:9 if i==3 else 5])
        y+=kepler(a,p,ecc[i],phase[i])@np.array([2.,-1.5,1.,2.6])
        Y.append(y+rng.normal(0.,a[:,3]*.3))
    Y=np.array(Y)
    seeds=true[:,None]*np.array([.997,1.003])
    r=refine(a,Y,seeds)
    assert list(r)==FIELDS
    for x in r.values():assert np.isfinite(x).all() and x.shape==(len(Y),2)
    print('injected, raw fit, harmonic fit (period), injected e, recovered e')
    print(np.column_stack([true,r['period'],ecc,r['ecc']]))
    assert np.max(abs(r['period']/true[:,None]-1.)[:3])<.004
    assert np.max(abs(r['ecc']-ecc[:,None])[:3])<.012
    assert abs(r['period'][3,1]/true[3]-1.)<.004
    assert r['rchi'][3,1]<r['rchi'][3,0]*.1
    for i,y in enumerate(Y):
        for b in [0,1]:
            base=baseline(a,b)
            orbit=kepler(a,*(r[k][i,b] for k in ['period','ecc','phase']))
            err=a[:,3];obs=y/err
            B=base/err[:,None]; A=np.column_stack([base,orbit])/err[:,None]
            u=fit(B,obs);v=fit(A,obs)
            P0=press(B,obs,gr);P1=press(A,obs,gr)
            known={'chi0':u@u/(n-B.shape[1]),'rchi':v@v/(n-A.shape[1]-3),'gain':u@u-v@v,
                'cvgain':max(-20,1-P1/P0),'outlier':np.max(abs(v)),
                'robust':np.sum(np.minimum(25,u*u)-np.minimum(25,v*v))}
            for name,val in known.items():
                np.testing.assert_allclose(r[name][i,b],val,rtol=1e-8,atol=2e-9,err_msg=name)
    swapped=refine(a,Y[::-1],seeds[::-1])
    for name,x in r.items():np.testing.assert_allclose(x,swapped[name][::-1],rtol=1e-10)
    print('Keplerian projection, weighted chi-square, PRESS by observation group, and order checks passed')
if __name__=='__main__':test()
