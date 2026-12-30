"""Global linearized profile analysis of the CD-35 2722 B spectra.

Calibrations are projected out before compressing the nightly velocity and
two line-profile components. Calibration priors match the Doppler baseline.
The log ratios for shape terms permit a separate arbitrary shift every night.
They cannot borrow evidence from an orbit or a selected frequency.
"""
from profile_segments import *
from scipy.linalg import cho_factor,cho_solve
from scipy.special import logsumexp
def inverse(A):
    return symmetric(cho_solve(cho_factor(A),np.eye(len(A))))
def proj(x,h,n,T,Q):
    a=np.zeros((len(x),len(T)))
    a[np.arange(len(x)),np.searchsorted(T,x)]=1.
    return h@a@Q.T
def pool():
    files=sorted(H.glob('block_*.npz'))
    assert len(files)==15
    data=[]
    for f in files:
        with np.load(f) as d:data.append((int(f.stem.split('_')[-1]),dict(d)))
    return combine_segments(data)
def combine_segments(data,cal=.55,expect=22,keys=None):
    if keys is None:keys=TAGS
    ix=np.concatenate([d['ix'] for k,d in data])
    seg=np.concatenate([d['ix']*0+k for k,d in data])
    se=np.concatenate([d['se'] for k,d in data])
    T=np.unique(ix);N=len(T);Q=helmert(N);u=N-1
    assert N==expect and np.min(np.bincount(ix)[T])>=3
    # In km/s. Mean of every segment is arbitrary and was projected out.
    C=np.diag((cal*se)**2)
    for sd,idx in [(.060,3*ix+seg%3),(.045,7*ix+seg//3)]:
        Z=sd*bg.groups(idx)
        C+=Z@Z.T
    G=block_diag(*[d['contrast'] for k,d in data])
    L=np.linalg.cholesky(G@C@G.T)
    v=len(L);r=len(keys)*u
    # Stack common nightly contrasts and calibration contrasts. All
    # response columns are retained for truth-to-measured injections.
    P=np.zeros((r+v,r+v));P[r:,r:]=np.eye(v)
    b=np.zeros(r+v);R=np.zeros((r+v,r))
    i=0;direct=[];a0=[]
    for h,d in data:
        assert np.array_equal(d['keys'],keys)
        A=d['contrast'];z=len(A)
        X=proj(d['ix'],A,z,T,Q)
        W=np.kron(np.eye(len(keys)),X)
        U=np.zeros((len(W),r+v));U[:,:r]=W;U[:z,r:]=L[i:i+z]
        P+=U.T@d['info']@U;b+=U.T@d['rhs']
        R+=U.T@d['response']@W
        direct.append(X);a0.append(A@d['v'])
        i+=z
    assert i==v
    S=P[:r,r:]@inverse(P[r:,r:])
    V=symmetric(P[:r,:r]-S@P[r:,:r]);a=b[:r]-S@b[r:]
    RR=R[:r]-S@R[r:]
    # Dense cross-check for the shift-only model.
    G0=np.vstack(direct)
    L0=block_diag(*[inverse(d['info'][:len(d['contrast']),:len(d['contrast'])]) for h,d in data])+G@C@G.T
    W=G0.T@inverse(L0)
    assert np.max(abs(W@G0-V[:u,:u]))<1.e-5
    assert np.max(abs(W@np.concatenate(a0)-a[:u]))<1.e-5
    return T,Q,V,a,RR
def models():
    yield 'standard',[],0.
    for i,b in enumerate(SCALES):
        pair=[1+i*2,2+i*2]
        for sd in (.25,.75,2.25):yield 'd%02d_s%03d'%(b*10,sd*100),pair,sd
        if i==1:
            for c in pair:yield ('odd' if c%2==0 else 'even'),[c],.75
    yield 'flex',list(range(1,len(TAGS))),.75
def fit():
    T,Q,P,a,R=pool()
    obs=[bg.read(D/'epochs.csv')[i] for i in T]
    n=len(T);u=n-1;h=len(TAGS)*u
    time=bg.col(obs,'bjd')
    t0,t,y,c=bg.supplied('segSpline')
    assert np.max(abs(t-time))<1.e-6
    rows=[];night=[];response=[];comp=[]
    rng=np.random.default_rng(654587)
    sref=None
    for name,cols,sd in models():
        i=np.concatenate([np.arange(k*u,(k+1)*u) for k in [0]+cols])
        M=P[np.ix_(i,i)].copy();b=a[i].copy()
        if cols:M[u:,u:]+=np.eye(len(i)-u)/sd**2
        C=inverse(M);v=C@b
        # Ratio under a free per-night Doppler vector. Proper normalized
        # Gaussian priors on each independent profile contrast.
        k=.5*(b@v-np.linalg.slogdet(M)[1])
        if cols:k-=(len(i)-u)*np.log(sd)
        if sref is None:sref=k
        delta=k-sref
        L=C[:u,:u];vel=Q.T@v[:u]*1000.
        cov=(Q.T@L@Q+np.mean(np.diag(L))/n)*1.e6
        # Invert the marginalized Doppler precision a second way.
        if cols:
            H0=M[:u,u:]@inverse(M[u:,u:])
            assert np.max(abs(inverse(M[:u,:u]-H0@M[u:,:u])-L))<1.e-9
        gain=Q.T@(C[:u]@P[i,:u])
        assert np.max(abs(gain-Q.T))<1.e-8
        if not cols:
            assert max(abs(vel-y))<1.e-3 and np.max(abs(cov-c))<.02,(max(abs(vel-y)),np.max(abs(cov-c)))
        res=dict(name=name,sd_kms=sd,terms='|'.join(TAGS[j] for j in cols),k=len(i),n=n,
                 shift_rms_ms=np.std(vel-y),shift_max_ms=max(abs(vel-y)),med_sd_ms=np.median(np.sqrt(cov.diagonal())),
                 std_ms=np.std(vel),min_eig=np.linalg.eigvalsh(cov)[0],ln_shape=delta,
                 zero_error=max(abs(vel-y)) if not cols else '',cov_error=np.max(abs(cov-c)) if not cols else '',
                 transfer_error=np.max(abs(gain-Q.T)))
        velcov=Q.T@L@Q*1.e6
        for jj,j in enumerate(cols):
            z=slice((jj+1)*u,(jj+2)*u)
            q0=Q.T@v[z];sigma=np.sqrt(np.diag(Q.T@C[z,z]@Q))
            for j0,g in enumerate(T):
                comp.append(dict(name=name,term=TAGS[j],date=obs[j0]['date'],ix=g,value=q0[j0],sd=sigma[j0]))
        for j0,g in enumerate(T):
            d=dict(name=name,ix=g,date=obs[j0]['date'],bjd=t[j0],velocity=vel[j0],delta=vel[j0]-y[j0],sd=np.sqrt(cov[j0,j0]))
            d.update({'c%02d'%j:l for j,l in enumerate(cov[j0])})
            night.append(d)
        # Transfer of a small signal on every night, measured in the
        # original and finer stellar templates. Constant modes cancel.
        for origin,S in [('native',P),('other',R)]:
            for j,src in enumerate(TAGS):
                B=Q.T@(C[:u]@S[i,j*u:(j+1)*u])@Q
                norm=np.linalg.norm(B)/np.sqrt(u)
                overlap=np.trace(B)/u
                response.append(dict(name=name,origin=origin,source=src,n=n,
                    rms_response=norm,mean_gain=overlap,
                    rms_residual=np.linalg.norm(B-overlap*(Q.T@Q))/np.sqrt(u),
                    max_singular=np.linalg.svd(B,compute_uv=False)[0]))
                if j==0 and origin=='other':
                    res.update(shift_gain=overlap,shift_rms_gain=norm)
        rows.append(res)
        np.savez_compressed(H/('fit_'+name+'.npz'),T=T,vel=vel,cov=cov,C=C,v=v,cols=cols,Q=Q,sd=sd,time=t,
               M=M,b=b,real=P[i,:],mismatch=R[i,:])
    bg.save(H/'fits.csv',rows);bg.save(H/'night.csv',night);bg.save(H/'profile.csv',comp)
    bg.save(H/'response.csv',response)
    for r in rows:print(r['name'],*(round(r[k],5) for k in ['ln_shape','shift_rms_ms','shift_max_ms','med_sd_ms','shift_gain']))
if __name__=='__main__':fit()

