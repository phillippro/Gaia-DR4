"""Independent AL checks. Run python -B multi/test_refine.py from the project root."""
import numpy as np
from refine import refine,FIELDS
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
    true=np.array([121.,561.,1250.,800.,273.82,401.34])
    ecc=np.array([.25,.55,.82,.65,.90,.956])
    phase=np.array([2.3,3.5,1.26,4.57,1.73,3.172])
    Y=[]
    for i,p in enumerate(true):
        y=baseline(a,i==3)@np.array([2.,-.2,.03,2.,5.,.4,-.3,.4,.1][:9 if i==3 else 5])
        y+=kepler(a,p,ecc[i],phase[i])@np.array([2.,-1.5,1.,2.6])
        Y.append(y+rng.normal(0.,a[:,3]*.3))
    Y=np.array(Y)
    seeds=true[:,None]*np.array([.997,1.003])
    clean=np.tile([0,1],(len(Y),1))
    r=refine(a,Y,seeds,clean)
    assert list(r)==FIELDS
    for x in r.values():assert np.isfinite(x).all() and x.shape==(len(Y),2)
    print('injected, raw fit, harmonic fit (period), injected e, recovered e')
    print(np.column_stack([true,r['period'],ecc,r['ecc']]))
    assert np.max(abs(r['period']/true[:,None]-1.)[:3])<.004
    assert np.max(abs(r['ecc']-ecc[:,None])[:3])<.012
    assert abs(r['period'][3,1]/true[3]-1.)<.004
    assert r['rchi'][3,1]<r['rchi'][3,0]*.1
    assert np.max(abs(r["period"][4:]/true[4:,None]-1.))<.004
    assert np.max(abs(r["ecc"][4:]-ecc[4:,None]))<.015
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
    # Arbitrary K and mixed channels. Include P/2, 2P and the annual aliases.
    p0=true[:,None]
    peaks=np.concatenate([seeds,p0*.5,2*p0,1./(1./p0+1./365.25),
                          1./abs(1./p0-1./365.25),np.full_like(p0,7.),np.full_like(p0,6500.)],axis=1)
    branches=rng.integers(0,2,peaks.shape)
    peaks=np.clip(peaks,7.0,6500.0)
    z=refine(a,Y,peaks,branches)
    assert np.all(z["ecc"]<=.97000001)
    span=np.ptp(t)*365.25
    assert np.all(abs(span/z['period']-span/peaks)<.50000001)
    assert np.all(z['period']>=7.-1.e-8) and np.all(z['period']<=6500.+1.e-8)
    assert np.all(z['period']/peaks<=2.+1.e-8) and np.all(peaks/z['period']<=1.65+1.e-8)
    # K=1 calls must return the very same solutions as the batched computation.
    for j in range(peaks.shape[1]):
        q=refine(a,Y,peaks[:,j:j+1],branches[:,j:j+1])
        for name in FIELDS:np.testing.assert_array_equal(z[name][:,j],q[name][:,0])
        for i in range(len(Y)):
            B=baseline(a,branches[i,j])
            X=kepler(a,*(z[k][i,j] for k in ['period','ecc','phase']))
            obs=Y[i]/a[:,3]
            A=np.column_stack([B,X])/a[:,3,None]
            v=fit(A,obs)
            np.testing.assert_allclose(v@v/(n-A.shape[1]-3),z["rchi"][i,j],rtol=1.e-7,atol=1.e-8)
    bad=[(peaks,branches+2),(peaks,branches[:,:2]),(peaks*2,branches), (np.full_like(peaks,np.nan),branches)]
    for periods,mask in bad:
        try:refine(a,Y,periods,mask)
        except ValueError:pass
        else:raise AssertionError('invalid arguments were accepted')
    print('Alias seed matrix, period/e bounds, K=1 vs K=8, channel flags and rejection checks passed')
    swapped=refine(a,Y[::-1],seeds[::-1],clean[::-1])
    for name,x in r.items():np.testing.assert_allclose(x,swapped[name][::-1],rtol=1e-10)
    print('Keplerian projection, weighted chi-square, PRESS by observation group, and order checks passed')
def development_stress():
    """Archive replay for diverse cadences. Uses historical development data only."""
    import sys,time
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(root/'science'))
    from inject import array,make
    from select_field import obs,read
    z=obs()
    table=read(root/'science/layout.csv')
    n=0;cpu=0.;samples=0;dev=[]
    ids=sorted(table,key=lambda r:len(z[r['source_id']]['epochs']['psi']))
    for idx in np.linspace(0,len(ids)-1,60).astype(int):
        row=ids[idx];d=z[row['source_id']];a=array(d);Y,_=make(row,d)
        y=Y[np.arange(4)*int(row['n_geom'])]
        peaks=np.tile([7.,17.,182.625,365.25,730.5,1220.,3615.,6500.],(len(y),1))
        branches=np.indices(peaks.shape).sum(0)%2
        start=time.process_time()
        r=refine(a,y,peaks,branches)
        cpu+=time.process_time()-start;samples+=peaks.size*len(a);n+=peaks.size
        for j in range(peaks.shape[1]):
            k=(j+idx)%len(y)
            B=baseline(a,branches[k,j])
            X=kepler(a,*(r[name][k,j] for name in ['period','ecc','phase']))
            A=np.column_stack([B,X])/a[:,3,None]
            v=fit(A,y[k]/a[:,3])
            dev.append(abs((v@v/(len(a)-A.shape[1]-3))/r['rchi'][k,j]-1))
            np.testing.assert_allclose(v@v/(len(a)-A.shape[1]-3),r['rchi'][k,j],rtol=1.e-7,atol=1.e-8)
    print('Seeds, mean N, CPU ms/seed, comparisons, max relative deviation in reduced chi-square',
          n,samples/n,cpu*1000/n,len(dev),max(dev))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--historical',action='store_true')
    args=p.parse_args()
    test()
    if args.historical:development_stress()
