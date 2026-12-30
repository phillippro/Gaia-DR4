"""Predictive density of a held-out point including the common random camera offset.
For each training sample use an exact IAS15 likelihood correction on TRAINING DATA ONLY.
Do not select, refit, rotate or translate orbits using the held-out point.
"""
from nbody import *
from held import define,K
def predict(i,n=4096):
    name,j,pre,folder,t=define(i%5,i//5)
    h=HOSTS[j];m=Model(K,drop=t);allm=Model(K);end=m.nw+len(h)*7
    X,M,w,z,Z,E=load(K,j,[folder],minruns=2)
    assert len(Z)==2
    rng=np.random.default_rng(150740+i);ix=resamp(w,n,rng)
    a0,delta,base,rem=translation(m)
    shift=rng.random(n)<.75
    y0=allm.y[:2*allm.ni].reshape(-1,2)[allm.d['ti']==t][0]
    g=int(np.flatnonzero(allm.d['ti']==t)[0])
    assert allm.isgr[g] and allm.d['bb'][g]
    select=np.ones(allm.N,dtype=bool);select[2*g:2*g+2]=False
    np.testing.assert_array_equal(allm.y[select],m.y)
    ci=allm.d['ci'][2*g:2*g+2,2*g:2*g+2]
    cams=np.flatnonzero(m.isgr)
    cov=np.stack([m.d['ci'][2*a:2*a+2,2*a:2*a+2] for a in cams])
    ident=np.eye(2)
    def camera(y,val,s):
        # posterior for 2D common GRAVITY offset, conditional on the training measurements
        v=np.linalg.inv(cov+s[0]**2*ident)
        V=np.linalg.inv(ident/s[4]**2+v.sum(0))
        d=(m.y-y)[:m.ni*2].reshape(-1,2)[cams]
        return val+V@np.einsum('ijk,ik->j',v,d),ci+s[0]**2*ident+V
    def normlog(y,c):
        d=y-y0
        return -.5*(d@np.linalg.solve(c,d)+np.linalg.slogdet(c)[1])-np.log(2.*np.pi)
    l=np.full(n,-np.inf);means=np.zeros((n,2));variances=np.tile(ident,(n,1,1))
    ld=np.full(n,-np.inf);worst=0.;start=time.time()
    for r,k in enumerate(ix):
        x=X[k].copy()
        if shift[r]:x[:m.nw]+=delta
        p,s=x[:end],x[end:]
        L,R=m.score(p,h,s)
        if L<-1.e90:continue
        q=p.copy();q[:m.nw]-=delta
        den=np.logaddexp(L+np.log(.25),m.score(q,h,s)[0]+np.log(.75))
        try:
            v=direct(allm,p,h)
        except (rebound.Escape,rebound.Encounter):continue
        y=v[select]
        if r<45:
            test=allm.predict(p,h)[0]
            u,C=camera(test[select],test[2*g:2*g+2],s)
            error=normlog(u,C)-(allm.score(p,h,s)[0]-L-np.log(2.*np.pi))
            worst=max(worst,abs(error))
            assert abs(error)<2.e-5,(error,worst)
        W,_=m.whiten(s)
        rn=W@(y-m.y)
        l[r]=L-den+.5*(R[14:17].sum()-rn@rn)
        means[r],variances[r]=camera(y,v[2*g:2*g+2],s)
        ld[r]=normlog(means[r],variances[r])
        if r%512==0:print(i,r,t,name,round(time.time()-start,2),flush=True)
    w=probability(l);v=probability(l+ld);mu=w@means
    Y=means-mu;C=np.einsum('i,ijk->jk',w,variances)+(Y.T*w)@Y
    d=y0-mu
    samples=means+np.einsum('ijk,ik->ij',np.linalg.cholesky(variances),rng.normal(size=(n,2)))
    def radius(x):return np.sqrt(np.maximum(0.,np.einsum('...i,ij,...j->...',x,np.linalg.inv(C),x)))
    value=logsumexp(l+ld)-logsumexp(l)
    chunks=[logsumexp(l[a]+ld[a])-logsumexp(l[a]) for a in np.array_split(np.arange(n),8)]
    row=dict(hd=K,time=t,i=i,model=name,j=j,drop_folder=folder,n=n,n_unique=len(set(ix)),training_z=z,spread=np.ptp(Z),
        seed=150740+i,ess=ess(w),maxw=max(w),direct_delta=logsumexp(l)-np.log(n),logp=value,
        pred_ess=ess(v),maxw_pred=max(v),chunk_se=np.std(chunks,ddof=1)/np.sqrt(len(chunks)),
        east=y0[0],north=y0[1],mean_e=mu[0],mean_n=mu[1],std_e=C[0,0]**.5,std_n=C[1,1]**.5,rho=C[0,1]/np.sqrt(C[0,0]*C[1,1]),
        d_e=d[0],d_n=d[1],dist=np.linalg.norm(d),mahal=radius(d),exceed=w@(radius(samples-mu)>=radius(d)),
        validate=worst,seconds=time.time()-start)
    if 'B' in h:
        P=M[ix,8+3*h.index('B')]
        row.update(pre500=w@((P>=470)&(P<540)),post500=v@((P>=470)&(P<540)),pre277=w@(abs(P/277.59-1.)<.05))
    for axis,q in zip([0,1],['e','n']):
        for label,val in zip(['025','16','50','84','975'],quant(samples[:,axis],w)):row[q+label]=val
    name='prediction_%02d'%i;out=O/'conditioned';out.mkdir(exist_ok=True)
    np.savez_compressed(out/(name+'.npz'),ix=ix,shift=shift,ld=ld,l=l,mean=means,c=variances,sample=samples)
    write(name,[row]);print(row)
def summary():
    rows=sum([read('prediction_%02d'%i) for i in range(35)],[])
    for r in rows:
        baseline=next(q for q in rows if q['model']=='M0' and q['time']==r['time'])
        a=next(q for q in rows if q['model']=='A' and q['time']==r['time'])
        r.update(score_M0=float(r['logp'])-float(baseline['logp']),score_A=float(r['logp'])-float(a['logp']))
    write('held_predictions',rows)
if __name__=='__main__':
    if sys.argv[1]=='summary':summary()
    else:predict(*map(int,sys.argv[1:]))

