"""Measure velocity and independent zero-moment line deformations.

Conditional linearization about the joint spectrum. Keep nuisance response
in the normal equations. The odd profile is a *difference* of two finite
differences with identical first moments. It cannot translate a line to
first order in the wavelength moment, but it can bias a Doppler fit at finite
resolution. Even profiles test changes of width. No orbital period is read.
"""
from spline_fit import *
from scipy.linalg import block_diag
import basis_gls as bg
H=D/'profiles'
SCALES=(2.,3.5,5.)
TAGS=['velocity']+[k+str(d) for d in SCALES for k in ['even','odd']]
def kernels(z,d):
    a=z(-d);b=z(d)
    # For a positive line shift S(x-shift) -> S(x) - shift*S'(x).
    return (a+b-2.*z(0.))/(2.*d),(a-b)/(2.*d)-(z(-2.*d)-z(2.*d))/(4.*d)
def moments():
    for d in SCALES:
        for p in (0,1):
            q=kernels(lambda v:np.array([v**p]),d)
            assert np.max(abs(np.array(q)))<1.e-12
def design(m):
    if m.ndim==1:m=m[:,None]
    return sparse.csr_matrix(m)
def directions(model,t,idx):
    co=model['spectrum'];a=model['amp'][idx]
    def z(shift,deriv=False):
        i,u,v=operator(t+shift,model['step'],len(co))
        return a*np.einsum('ij,ij->i',co[i],-v if deriv else u)
    columns=[z(0.,True)]
    for d in SCALES:columns.extend(kernels(z,d))
    return np.column_stack(columns)
def reduce(h,compare=True):
    H.mkdir(exist_ok=True)
    moments()
    path=F/f'pixels_{h:02d}.npz'
    mr=next(r for r in bg.read(D/'basis_manifest.csv') if int(r['h'])==h)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==mr['sha']
    stat=next(r for r in bg.read(F/f'status_prod_{h:02d}.csv') if r['label']=='joint')
    assert stat['accepted']=='True'
    ref=[r for r in bg.read(F/f'rv_prod_{h:02d}.csv') if r['label']=='joint']
    g=pixels(h,.90,-1)
    meta,y=solve(g,training='profiles')
    dates=y['ix'];n=len(dates);j=y['idx'];l=6
    np.testing.assert_array_equal(dates,bg.col(ref,'ix'))
    np.testing.assert_allclose(y['v'],bg.col(ref,'shift'),rtol=0.,atol=.00001)
    z,r=profile_block(h,g,meta,y,compare)
    np.savez_compressed(H/f'block_{h:02d}.npz',**z)
    r['max_difference']=np.max(abs(y['v']-bg.col(ref,'shift')))*1000.
    bg.save(H/f'check_{h:02d}.csv',[r])
    print(r,flush=True)
def profile_block(h,g,meta,y,compare=True,finer=None,basis=None,keys=None):
    if basis is None:basis=directions
    if keys is None:keys=TAGS
    dates=y['ix'];n=len(dates);j=y['idx'];l=6
    kh=basis(y,y['Xstar'],j)
    a=y['full_design'];iv=y['weights']
    assert np.max(abs(np.array(a[:,:n].sum(axis=1)).ravel()-kh[:,0]))<1.e-11
    # An independent, finer spectrum gives a mismatch experiment.
    alt=solve(g,1.45,.013,True) if finer is None else finer
    assert alt is not None
    t=g[-1][:,1]+alt[1]['shiftgrid']-alt[1]['v'][j]
    other=basis(alt[1],t,j)
    assert kh.shape==other.shape==(len(j),len(keys))
    k=kh.shape[1]
    cols=j[:,None]+np.arange(k)[None,:]*n
    K=mat(cols,kh,n*k);K2=mat(cols,other,n*k)
    # Mean velocity, depth and each mean line-profile coefficient are
    # unidentifiable. Project them out with orthonormal contrast matrices.
    Q=helmert(n);G=block_diag(*([Q]*k))
    V=np.eye(n*l)
    othercols=[t for t in range(n*l) if t%l]
    C=np.vstack([V[othercols],np.kron(Q,np.eye(l)[0:1])])
    L=block_diag(G,C)
    U=sparse.hstack((K,a[:,n:]),format='csr')
    U2=sparse.hstack((U,K2),format='csr')
    W=y['base_map'];R=y['normal'];B=(W@U2).toarray()
    M=U.T.multiply(iv).tocsr()
    P=(M@U2).toarray()-B[:,:U.shape[1]].T@banded(R,B)
    P[:,:U.shape[1]]+=np.diag(np.r_[np.zeros(n*k),y['lin'][n:]])
    score=M@y['flux_residual']-B[:,:U.shape[1]].T@banded(R,y['spectrum_rhs'])
    score[n*k:]+=y['small_rhs'][n:]-(M@y['flux_residual'])[n*k:]
    # Eliminate all depth, continuum and telluric coefficients.
    I=symmetric(L@P[:,:U.shape[1]]@L.T)
    s=L@score;test=L@P[:,U.shape[1]:]@G.T
    z=G.shape[0];v=n-1
    R0=np.linalg.solve(I[z:,z:],I[z:,:z]).T
    P0=symmetric(I[:z,:z]-R0@I[z:,:z])
    schur=s[:z]-R0@s[z:];raw=test[:z]-R0@test[z:]
    C0=np.linalg.inv(P0[:v,:v])
    err=np.max(abs(Q.T@C0@Q-y['cov']))
    correction=Q.T@C0@schur[:v]
    assert err<5.e-7 and max(abs(correction))<.0002,(err,max(abs(correction)))
    # Anchor exactly at the converged velocity. Preserve the
    # residual score for each new profile after fitting free shifts.
    schur-=P0[:,:v]@C0@schur[:v]
    assert max(abs(schur[:v]))<1.e-6
    rhs=schur+P0[:,:v]@(Q@y['v'])
    verify=0.
    if compare:
        # Profile and directly eliminate the same linearized block.
        rng=np.random.default_rng(521721+h)
        for _ in range(6):
            f=rng.normal(0.,.18,z)
            a=np.r_[f,np.linalg.solve(I[z:,z:],s[z:]-I[z:,:z]@f)]
            c=np.r_[np.zeros(z),np.linalg.solve(I[z:,z:],s[z:])]
            val=lambda x:.5*x@(I@x)-s@x
            v0=.5*f@(P0@f)-f@(s[:z]-R0@s[z:])
            verify=max(verify,abs(val(a)-val(c)-v0))
        assert verify<5.e-6
    pack=dict(info=P0,rhs=rhs,response=raw,ix=dates,
            se=y['se'],v=y['v'],keys=keys,contrast=Q)
    r=dict(h=h,dates=n,pixels=meta['pixels'],min_signal=np.linalg.eigvalsh(P0)[0],covariance_error=err,
           max_rv_step=1000.*np.max(abs(correction)),score_error=verify,
           sd_velocity=1000.*np.median(y['sd']))
    return pack,r
def eligible():
    return sorted(int(r['h']) for f in F.glob('status_prod_*.csv') for r in bg.read(f)
                  if r['label']=='joint' and r['accepted']=='True')
if __name__=='__main__':
    i=int(sys.argv[1]);keys=eligible();assert len(keys)==15
    reduce(keys[i])

