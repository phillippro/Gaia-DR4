"""Posterior displacements in the wide pair and predictions for each Gaia A fold."""
from us_fit import *
DIR=US/'posterior'
def sample(v,rng,n):
    r=v.ravel()
    w=np.exp(r-logsumexp(r))
    return np.unravel_index(np.searchsorted(np.cumsum(w),(np.arange(n)+rng.random())/n),v.shape)
def cond(s,X,j,code,train):
    # Predictions for a withheld group include correlated noise
    # through the covariance and a flat prior on position and motion.
    H=s.extra(code)
    d=np.zeros(s.N);d[s.a]=j**2
    C=s.C+H@H.T+np.diag(d)
    c=C[np.ix_(train,train)]
    L=np.linalg.cholesky(c);W=np.linalg.inv(L)
    Q,R=np.linalg.qr(W@X)
    V=np.linalg.inv(R);K=V@Q.T@W
    assert np.max(abs(K@X-np.eye(len(R))))<1.e-7
    if train.all():return K,V
    Xo=s.X[~train];co=C[np.ix_(~train,train)];k=co@np.linalg.inv(c)
    R0=Xo-k@X;g=k+R0@K
    std=C[np.ix_(~train,~train)]-k@co.T+(R0@V)@(R0@V).T
    assert np.all(np.diag(std)>0.)
    return g,std
def compute(code,rep,N,source='full'):
    s=Data();rng=np.random.default_rng(zlib.crc32(f'post_{rep}_{code}_{source}'.encode()))
    with np.load(PATH/f'joint_{source}_main_{rep}.npz')as a:
        p,m,z,log=[a[k]for k in ['p','m','z','v'+code]]
    f=invmass(z[:,1]);b=light_fraction(z,code);q=27.+53.*z[:,3]
    X=np.concatenate([project(predict(p[i:i+1024],s.t),s.U)for i in range(0,len(p),1024)])
    pred=scene(s,X,f,b,q,code)
    reports=[];stats=[]
    for fold in (None,0,1,2,3,4):
        a=Metric(s,code,fold)
        v=a.full(pred);keep=a.keep
        idx,k=sample(v,rng,N)
        y=s.y[keep][None,:]-pred[idx][:,keep]
        if fold is None:
            assert np.max(abs(logsumexp(v,axis=1)-log))<1.e-6
            params=np.zeros((N,len(s.where)))
            for j in np.unique(k):
                z0=k==j
                C,V=cond(s,a.X,a.j[j],code,keep)
                params[z0]=y[z0]@C.T+rng.normal(size=(z0.sum(),len(C)))@V.T+s.where
            tmp=p[idx];m0=m[idx];fraction=f[idx]
            d=predict(tmp,np.array([0.]))[:,0];pm=predict(tmp,np.array([0.]),True)[:,0]
            r=params[:,4:6]-params[:,:2];mu=params[:,6:8]-params[:,2:4]
            u=mu+fraction[:,None]*pm
            sep=np.linalg.norm(r,axis=1)/params[:,8]
            vel=np.linalg.norm(mu,axis=1)/params[:,8]*4.74047
            vesc=np.sqrt(2.*(m0+49./J)/sep)*T*4.74047
            extra=np.c_[fraction,b[idx],q[idx],a.j[k],vel,vesc,vel/vesc]
            out=dict(tag=source,code=code,rep=rep,n=N,fBound=(vel<vesc).mean())
            info=dict(pi=params[:,8],f=fraction,beta=b[idx],width=q[idx],jitter=a.j[k],
               pmE=mu[:,0],pmN=mu[:,1],vE=u[:,0],vN=u[:,1],speed=vel,escape=vesc,ratio=vel/vesc,
               mAb=m0*fraction*J,period=tmp[:,0],sma=(tmp[:,0]**2*m0)**(1./3.),ecc=tmp[:,1],
               reflex=fraction*np.linalg.norm(d,axis=1),refSpeed=fraction*np.linalg.norm(pm,axis=1))
            for name,h in info.items():qstats(out,name,h,np.full(N,1./N))
            stats.append(out)
            if code=='gauss':np.savez_compressed(PATH/f'physical_{source}_{rep}.npz',orb=tmp,beta=extra,coeff=params,m=m0,origin=idx)
            continue
        # The posterior fold-mean error can be compared across models
        # without counting multiple reductions as different observations.
        mu=np.empty((N,(~keep).sum()));d0=np.zeros_like(mu)
        for j in np.unique(k):
            h=k==j
            g,C0=cond(s,a.X,a.j[j],code,keep)
            mu[h]=pred[idx[h]][:,~keep]+y[h]@g.T
            d0[h]=np.diag(C0)
        m1=mu.mean(0);sd=np.sqrt(mu.var(0)+d0.mean(0))
        for h,j in enumerate(np.flatnonzero(~keep)):
            reports.append(dict(tag=source,rep=rep,code=code,fold=fold,id=s.trans[j],t=s.t[j],u=s.U[j,0],v=s.U[j,1],
                         y=s.y[j],model=m1[h],width=sd[h],res=s.y[j]-m1[h],sigma=(s.y[j]-m1[h])/sd[h]))
    return reports,stats
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    labs=sys.argv[1].split(',');k=labs[i%len(labs)];rep=i//len(labs)
    DIR.mkdir(exist_ok=True)
    r,q=compute(k,rep,int(sys.argv[2]))
    save(DIR/f'predict_{k}_{rep}.csv',r);save(DIR/f'params_{k}_{rep}.csv',q)
    print(rep,k,'done',len(r),q[0]['ratio50'],flush=True)
