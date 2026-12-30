"""Paired forecast of six archived but withheld spectral observations.
The sensitivity depends on both measurement noise and WHICH line-profile
variations appear in 2026. Test examples. No assumption on the distribution
of those variations is needed to score the eventual observations.
"""
from score_profiles import *
from scipy.optimize import linear_sum_assignment
def historical():
    z=np.load(D/'profiles'/'fit_d50_s075.npz')
    with open(D/'epochs.csv') as fh:train=list(csv.DictReader(fh))
    u=len(z['Q'])
    prior=z['M'].copy()
    prior[u:,u:]-=np.eye(2*u)/.75**2
    K=np.linalg.inv(prior)
    T=np.kron(np.eye(3),z['Q'].T)
    V=T@K@T.T*1.e6;Y=(T@K@z['b']).reshape(3,-1)*1000.
    # Use distinct columns with similar terrestrial velocity. Preserve
    # v-odd correlations and the dependence on the calibration.
    old=np.array([float(train[i]['BERV']) for i in z['T']])
    new=np.array([float(r['berv']) for r in epochs()])
    a,s=linear_sum_assignment(abs(new[:,None]-old[None,:]))
    assert list(a)==list(range(6))
    i=(np.arange(3)[:,None]*len(old)+s[None,:]).ravel()
    R=project(V[np.ix_(i,i)])
    return R,Y[1:],z['T'][s]
def direct(x,R,u,raw):
    # Evaluate the conditional via a 15-variate joint normal. This does
    # not use a posterior or a transformation of the data vector.
    G=np.kron(x['slope'][u],np.eye(5))
    P=np.vstack([G,np.eye(10)])
    M=R+SD**2*(P@P.T)
    M[:5,:5]+=x['cov'][u]
    d=raw.copy();d[:5]-=x['mu'][u]
    def n(y,H):return -.5*(np.linalg.slogdet(H)[1]+len(y)*np.log(2.*np.pi)+y@np.linalg.solve(H,y))
    return n(d,M)-n(d[5:],M[5:,5:])
def check(n=1):
    rng=np.random.default_rng(318253)
    R,Y,i=historical()
    raw=rng.normal(size=18)*200.
    delta=np.repeat([568765.,-93254.,313332.],6)
    A=H.T@R@H
    np.testing.assert_allclose(project(A),R,rtol=1.e-8,atol=1.e-8)
    v=H@raw
    for key in ['joint','fixed']:
        for sat in (0,1):
            x=mixture(key,sat,n)
            m=matrices(x,R)
            scores=score(np.stack([v,H@(raw+delta)]),m)
            assert abs(scores[0]-scores[1])<1.e-7
            idx=rng.choice(len(x['lw']),100,replace=False)
            z=np.array([direct(x,R,u,v)+x['lw'][u] for u in idx])
            sl={k:a[idx] for k,a in m.items()}
            dif=abs(score(v,sl)[0]-logsumexp(z))
            assert dif<1.e-7
            print(key,sat,'full Gaussian identity',dif,'offsets',abs(scores[0]-scores[1]))
    print('proxy ix',i,'median error',np.sqrt(np.diag(R)).reshape(3,5).mean(axis=1))
    run(v,R,n)
def samples(m,Y,rng,N,shapes,which):
    # Shape rows are the observed (noisy) contrasts. Draw velocities
    # from the matching conditional distribution of the generating model.
    ind=rng.choice(len(m['mu']),size=N,p=np.exp(m['lw']))
    offsets=np.einsum('nij,nj->ni',m['B'][ind],shapes)
    w=np.linalg.cholesky(m['G'][ind])
    y=m['mu'][ind]+offsets+np.einsum('nij,nj->ni',w,rng.normal(size=(N,5)))
    return np.column_stack([y,shapes])
def metrics(label,olddiff,info,f,sd,idx,q,err):
    dif=q.copy()
    return dict(scenario=label,generating=info,comparison=f,sigma=sd,proxy_ix=' '.join(map(str,idx)),
        n=len(q),expected_ln=np.mean(q),MCse=np.std(q)/np.sqrt(len(q)),ln05=np.percentile(dif,5),
        ln50=np.median(dif),ln95=np.percentile(dif,95),positive=np.mean(q>0.),gt10=np.mean(q>np.log(10.)),
        gt100=np.mean(q>np.log(100.)),lt_tenth=np.mean(q< -np.log(10.)),lt_001=np.mean(q< -np.log(100.)),
        old=olddiff,net10=np.mean(q+olddiff>np.log(10.)),ess05=np.percentile(err,5),ess50=np.median(err))
def experiment(k,n=3,N=2048):
    seed=4924935+71*k
    rng=np.random.default_rng(seed)
    R,Y,idx=historical()
    frac=[1.,1.75,.65][k//4];R*=frac**2
    k0=k%4
    lab=['steady','empirical','working','aligned'][k0]
    inds=['joint0','fixed1','joint1','fixed0']
    models={key:mixture(key[:-1],int(key[-1]),n) for key in inds}
    fit={key:matrices(x,R) for key,x in models.items()}
    if k0==0:
        shape=np.zeros((N,10))
    if k0==1:
        # Draw measured shape coefficients from historical nights, as
        # examples, without imposing a period or temporal independence on
        # actual data. No new noise since the indicators are already noisy.
        pick=rng.integers(Y.shape[1],size=(N,6))
        shape=np.einsum('ik,jnk->nji',Q,Y[:,pick]).reshape(N,10)
    if k0==2:
        shape=rng.multivariate_normal(np.zeros(10),R[5:,5:]+SD**2*np.eye(10),size=N)
    if k0==3:
        # Construct difficult observed indicators. Choose an odd curve
        # so that the predicted *mean* fixed1 velocity is exactly the
        # mean joint0 velocity. Both include measurement covariance.
        def avg(key):
            x=fit[key];w=np.exp(x['lw'])
            return w@x['mu'],np.einsum('n,nij->ij',w,x['B'][:,:,5:])
        v,A=avg('fixed1');u,B=avg('joint0')
        d=np.linalg.solve(B-A,v-u)
        shape=np.tile(np.r_[np.zeros(5),d],(N,1))
    for m in fit.values():m['F']=np.ascontiguousarray(m['F'])
    rows=[]
    for key in inds:
        y=samples(fit[key],Y,rng,N,shape,key)
        other={'joint0':['fixed1','joint1'],'fixed1':['joint0','fixed0'],'joint1':['joint0'],'fixed0':['fixed1']}[key]
        def densities(model):
            groups=[score(y[i:i+32],fit[model],True) for i in range(0,N,32)]
            return np.concatenate([g[0] for g in groups]),np.concatenate([g[1] for g in groups])
        num,ess=densities(key)
        for b in other:
            den,other_ess=densities(b)
            r=metrics(lab,models[key]['logz']-models[b]['logz'],key,key+'/'+b,frac,idx,num-den,np.minimum(ess,other_ess))
            r.update(seed=seed,n_reps=n,rms_shapes=np.sqrt(np.mean(shape**2)),own_ess05=np.percentile(ess,5))
            rows.append(r)
            print(lab,frac,key,b,r['ln50'],r['gt10'],r['own_ess05'],flush=True)
    with (D/'profiles'/('future_validation_%02d.csv'%k)).open('w') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    import sys
    if sys.argv[1]=='check':check(int(sys.argv[2]))
    else:experiment(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
