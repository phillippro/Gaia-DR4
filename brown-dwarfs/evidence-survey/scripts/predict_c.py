"""HD 206893 c. Out-of-sample predictions for archive dates.

None of the selected c visits are in the training set. Keep the previously adopted B
mixture and condition on the annual GRAVITY error of that calendar year.
Other astrometry and velocities already entered the joint fit.
"""
from fringe_scores import *
from scipy.ndimage import map_coordinates
def images(m,x,h,t):
    y=predict(m,x,h,t)[0][:,:,:2]
    _,c,ma,mb,mc,plx=unp(x[:,:16])
    o=cart(c,ma+mc/MJ,np.asarray(t)-m.t0)[0][:,:,:2]*plx[:,None,None]
    for i,s in enumerate(h):
        if s!='A':continue
        j=16+7*i
        o+=additional(np.asarray(t)-m.ref,x[:,j:j+7],ma,plx,True)[:,:,:2]
    return y,o
def path(i,extension=0):
    return O/('cmore' if extension else 'cprior')/('forecast_%02d.npz'%i)
def one(i,n=32768,extension=0):
    rep,j=divmod(i,5)
    m,_=init('jul','main','hill')
    k=m.k;h=HOSTS[j];d=m.d
    rng=np.random.default_rng(90561+rep*100+j)
    target,info=list(list_results(k,j,[directory('jul','main','hill')]))[rep]
    with np.load(target) as f:
        w=probability(f['lw']);idx=resamp(w,n,rng);x=f['x'][idx]
    key=16+7*len(h)
    sig=x[:,key:]
    old=np.flatnonzero(m.isgr);existing=d['ti'][old]
    times=np.r_[60127.26,59454.125]
    if extension:
        with (D/'inputs'/'archive_dates.csv').open() as f:dates=list(csv.DictReader(f))
        times=np.array([float(d['mjd']) for d in dates if d['hd']=='206893' and d['body']=='c' and int(float(d['mjd'])) in (59453,60462,60465,60491,60834)])
        assert len(times)==5
    count=len(times)
    for date in times.astype(int):
        assert not np.any((existing.astype(int)==date)&~d['bb'][old])
    B,C=images(m,x,h,np.r_[existing,times])
    p=np.where(d['bb'][old][None,:,None],B[:,:-count],C[:,:-count])
    tests=[]
    for ii in range(6):
        yy=m.predict(x[ii,:key],h)[0][:m.ni*2].reshape(-1,2)
        tests.append(np.max(abs(p[ii]-yy[old])))
    assert max(tests)<2.e-7,tests
    result=[];out=dict(seed=info['seed'],ref=times,idx=idx,jitter=sig[:,0],annual=sig[:,4])
    for order,t in enumerate(times):
        label=str(int(t))
        sel=np.flatnonzero(np.floor((existing-51544.)/365.25)==np.floor((t-51544.)/365.25))
        A=np.eye(2)[None,:,:]/sig[:,4,None,None]**2
        v=np.zeros((n,2))
        signal=[]
        for g in sel:
            a=old[g];q=slice(2*a,2*a+2);z=d['xy'][q];cov=d['ci'][q,q]
            if a in d['fringes']:
                nodes=d['fringes'][a]
                assert len(nodes)==1
                z=nodes[0,:2];cov=as_cov(nodes[0])
            K=cov+np.eye(2)[None,:,:]*sig[:,0,None,None]**2
            W=np.linalg.inv(K)
            A=A+W
            v+=np.einsum('nij,nj->ni',W,z-p[:,g])
            signal.append((z-p[:,g],K))
        Z=np.linalg.inv(A)
        offset=np.einsum('nij,nj->ni',Z,v)
        # Check conditioning against a separate block Gaussian expression.
        err=[]
        for a in range(8):
            f=sig[a,4]**2
            T=np.tile(np.eye(2),(1,len(signal)))
            G=block_diag(*[r[a] for _,r in signal])+f*T.T@T
            K=f*T@np.linalg.inv(G)
            q=K@np.concatenate([r[a] for r,_ in signal])
            r=f*(np.eye(2)-K@T.T)
            err.append(max(np.max(abs(offset[a]-q)),np.max(abs(Z[a]-r))))
        assert max(err)<1.e-8 and len(sel)>0
        V=Z+np.eye(2)*sig[:,0,None,None]**2
        pos=C[:,order-count];pred=pos+offset
        bpos=B[:,order-count]
        assert np.array_equal(bpos,B[:,len(existing)+order])
        assert np.array_equal(pos,C[:,len(existing)+order])
        out['p'+label]=pred;out['C'+label]=V;out['true'+label]=pos
        out['B'+label]=bpos
        obs=pred+np.einsum('nij,nj->ni',np.linalg.cholesky(V),rng.normal(size=(n,2)))
        a=dict(hd=k,date=t,model=j,rep=rep,seed=info['seed'],n=n,n_elem=len(sel),
               ess=ess(w),angle=max(tests),conditioning=max(err))
        for e,xy in [('sky',pos),('reg',pred),('obs',obs),('offset',offset),('bc',bpos-pos)]:
            for b,axis in enumerate(('E','N')):
                for c,val in zip(('05','16','50','84','95'),np.quantile(xy[:,b],[.05,.16,.5,.84,.95])):a[e+axis+c]=val
        result.append(a)
    path(i,extension).parent.mkdir(exist_ok=True)
    if extension==2:  # verify complete identity with previous posterior draws
        with np.load(path(i,extension)) as old:
            assert set(old.files)==set(out)
            for key,y in out.items():assert np.array_equal(old[key],y),key
        write('same_draws_%02d'%i,[dict(rep=rep,model=j,n=n,keys=len(out),equal=1)])
    else:
        np.savez_compressed(path(i,extension),**out)
    write(('cmore_%02d' if extension else 'cprior_%02d')%i,result);print(result[0],flush=True)
if __name__=='__main__':one(*map(int,sys.argv[1:]))
