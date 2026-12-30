"""Linearized B-only search controls in the neighborhood of the fitted known orbits."""
from periods import *
def diagnostic(m):
    # Compare direct compression of the recorded scans with the separate catalogue solution.
    t=m.epochs
    s,c=m.s,m.c0
    d=np.column_stack([s,c,m.pf,s*t,c*t,m.g['tmpl'],s*(t*t-2.25)/2,c*(t*t-2.25)/2,
                       s*t*(t*t-4)/6,c*t*(t*t-4)/6])
    obs=m.g['y']+offsets(t,s,c,m.pf)*float(meta['rv_used_in_astrometry'])/np.median(V['rv'])
    b=np.linalg.lstsq(d/m.g['sig'][:,None],obs/m.g['sig'],rcond=None)[0]
    rows=[]
    for k,j in zip(['acceleration_ra','acceleration_dec','derivative_acceleration_ra',
                    'derivative_acceleration_dec','parallax'],[6,7,8,9,2]):
        cat=float(meta[k])
        se=float(meta[k+'_error'])
        rows.append(dict(term=k,epoch_solution=b[j],catalogue=cat,catalogue_error=se,difference_in_catalogue_errors=(b[j]-cat)/se))
    write('catalogue_check.csv',rows)
    print('coefficients',np.round(b,6),flush=True)
    assert np.all(np.abs([r['difference_in_catalogue_errors'] for r in rows])<.6)
def groupno(t):
    return np.cumsum(np.r_[0,np.diff(t)>4])
def group_lift(m,v):
    # Go back from profiled along-scan coordinates to the whitened transit space.
    # Assemble independent group indices by instrument. Simultaneous sky coordinates share signs.
    assert not m.rvs and m.gaia and np.allclose(m.cov,np.diag(m.g['sig']**2))
    img,hr,ast,rv,pr=m.blockslices
    L=np.zeros((m.nobs+5,m.nobs))
    L[:ast.start,:ast.start]=np.eye(ast.start)
    L[ast.start:-1,ast]=(m.alop*m.g['sig']).T
    L[-1,-1]=1.
    assert np.allclose(L.T@L,np.eye(m.nobs))
    raw=L@v.fun
    Q=np.linalg.qr(v.jac)[0]
    leverage=np.sum((L@Q)**2,axis=1)+1-np.sum(L*L,axis=1)
    assert np.max(leverage)<1.
    whiten=raw/np.sqrt(1-leverage)
    # Earlier and interferometric positions from the same date receive a common sign.
    im=np.repeat(np.unique(m.base.g['mjd'].astype(int),return_inverse=True)[1],2)
    g=groupno(m.base.s[:,0])+max(im)+1
    a=m.groups+max(g)+1
    labels=np.r_[im,g,a,a.max()+1]
    res=np.zeros((len(labels),labels.max()+1))
    res[np.arange(len(labels)),labels]=whiten
    return L.T@res,leverage

def run(N=4999):
    m=Joint()
    diagnostic(m)
    v=m.fit(params('gaia')['none'])
    U=np.linalg.qr(v.jac)[0]
    p=np.loadtxt(OUT/'grid.csv',delimiter=',',skiprows=1)[:,0]
    def sub(t):
        X=residualize(U,design(m,'B',t,v.x[15])[:,:4])
        return np.linalg.qr(X)[0].T
    A=np.vstack([sub(t) for t in np.r_[p,P0]])
    obs=((A@v.fun).reshape(-1,4)**2).sum(1)
    np.testing.assert_allclose(obs[:-1],np.loadtxt(OUT/'grid.csv',delimiter=',',skiprows=1)[:,1],atol=1.e-4)
    d,lever=group_lift(m,v)
    print('observed',p[np.argmax(obs[:-1])],obs[:-1].max(),obs[-1],'groups',d.shape[1],max(lever),flush=True)
    rows=[]
    rng=np.random.default_rng(206893)
    for tag in ['gaussian','grouped']:
        observations=[]
        if tag=='grouped':F=A@d
        else:F=A
        for j in range(0,N,250):
            shape=(F.shape[1],min(250,N-j))
            eps=rng.normal(size=shape) if tag=='gaussian' else rng.choice([-1.,1.],size=shape)
            scores=np.sum((F@eps).reshape(-1,4,shape[1])**2,axis=1)
            observations.append(np.vstack((scores[:-1].max(0),scores[-1])))
        mx,loc=np.hstack(observations)
        np.savetxt(OUT/('noise_'+tag+'.csv'),np.c_[mx,loc],delimiter=',',header='max_score,score_at_277d',comments='')
        for test,z,arr in [('B_grid',obs[:-1].max(),mx),('B_P0_fixed',obs[-1],loc),('B_P0_vs_grid',obs[-1],mx)]:
            b=int(np.sum(arr>=z))
            rows.append(dict(noise=tag,statistic=test,score=z,exceed=b,trials=N,p=(b+1)/(N+1),
                             floor=1/(N+1),q99=np.quantile(arr,.99)))
            print(rows[-1],flush=True)
    write('calibration.csv',rows)
if __name__=='__main__':run()
