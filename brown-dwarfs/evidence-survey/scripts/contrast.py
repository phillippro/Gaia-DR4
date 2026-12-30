"""A comparison without absolute astrometry, using a third resolved source.
The inner displacement of the star cancels between simultaneous B-A and c-A.
c has its own uncertain orbit, and that uncertainty must be propagated.
"""
from absolute_modes import *
def project(rows,kind,season):
    assert kind=='sync'
    t=np.array([float(q['bmjd'])for q in rows])
    dt=(t-t.mean())/YR
    terms=[dt**0,dt,dt**2]
    if season:
        j=np.array([int(q['season'])for q in rows])
        terms.extend(j==i for i in sorted(set(j))[1:])
    X=np.kron(np.column_stack(terms),np.eye(2))
    R=null_space(X.T).T
    assert np.max(abs(R@X))<1.e-9
    np.testing.assert_allclose(R@R.T,np.eye(len(R)),atol=1.e-10)
    return R,t,[0.]
def reference(g,t,offsets,R):
    m,x,h,v=(g[q]for q in ['m','x','h','v'])
    assert m.known and not 'B' in h and offsets==[0.]
    rel,A,B=predict(m,x,h,t)
    b,c,ma,mb,mc,plx=unp(x[:,:16]);mb=mb/MJ;mc=mc/MJ
    total=ma+mb+mc
    outer=cart(b,total,t-m.t0)[0][:,:,:2]*plx[:,None,None]
    inner=cart(c,ma+mc,t-m.t0)[0][:,:,:2]*plx[:,None,None]
    C=-(mb/total)[:,None,None]*outer+(ma/(ma+mc))[:,None,None]*inner
    cA=C-A[:,:,:2]
    y=rel[:,:,:2]-cA
    compare=outer-(ma/(ma+mc))[:,None,None]*inner
    err=np.max(np.abs(y-compare))
    assert err<1.e-8
    np.testing.assert_allclose(y,B[:,:,:2]-C,atol=1.e-8,rtol=1.e-10)
    return 1000.*y.reshape(len(x),-1)@R.T,err,0.
if __name__=='__main__':
    from alias_trials import ensemble
    ensemble(KEYS.index('206893'),sys.argv[1]=='check',contrast=True)
