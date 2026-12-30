"""Recover calibrated Gaia motions and leave-one-year predictions.

Draw nuisance astrometry conditional on the image orbit, jitter and AL
weights. Sample training fits again for held-out epochs. External
environment measurements are comparison values, never likelihood terms.
"""
from ao_short import *
def basis(d,pa):
    scale=np.hypot(pa['error'],.20)
    return np.c_[d['X'],d['pf']*scale,d['col']*.15],scale
def nuisance(d,pa,metric,yr,mask,mean,sd,rng):
    # mean contains the nonlinear astrometric contribution. Integrate a
    # common, normalized parallax and chromatic correction on the AL track.
    n=len(mean);t=d['t'];P,scale=basis(d,pa)
    out=np.zeros((n,6));full=np.zeros_like(mean)
    w=metric.values(mean)
    a=np.cumsum(np.exp(w-logsumexp(w,axis=1)[:,None]),axis=1)
    j=np.sum(a<rng.random(n)[:,None],axis=1)
    jitter=metric.j[j]
    normals=rng.normal(size=(n,6));Z=P[mask]
    y0=metric.y0
    assert sd.shape==t.shape
    for key in np.unique(j):
        use=j==key;v=metric.j[key]
        sig=np.hypot(sd[mask],v)
        B=np.vstack((Z/sig[:,None],np.eye(6)[4:]))
        Q,R=np.linalg.qr(B);S=np.linalg.inv(R)
        q=y0[mask]-mean[use][:,mask]
        mat=((q/sig)@Q[:-2,:]+normals[use])@S.T
        out[use]=mat
        full[use]=mean[use]+mat@P.T
    off=out[:,2:4]+d['pmref']
    return out,off,pa['parallax']+scale*out[:,4],jitter,y0-full
def new(tag,code,setup,rep,N,size=4096):
    d=samples();pa=prior_a()
    t=d['t'];use=d['used'].astype(bool)
    if setup=='clean':use=d['standard'].astype(bool)
    fold=np.clip(np.floor(t+2.56).astype(int),0,4)
    train={'in':use}
    train.update({'omit'+str(i):use&(fold!=i)for i in range(5)if np.any(use&(fold==i))})
    seed=zlib.crc32(f'bcPost_{tag}_{setup}_{rep}'.encode())
    rng=np.random.default_rng(seed)
    U=qmc.Sobol(5,seed=seed).random_base2(N)
    h,F,beta,ix=parameters('hold',d,U)
    n=len(h)
    pos=np.empty((n,len(t)))
    for a in range(0,n,2048):pos[a:a+2048]=project(predict(h[a:a+2048],t),d)
    # Width is a profile sigma for the Gaussian model and a threshold for step.
    width=75.+110.*U[:,3]if code=='step'else np.zeros(len(U)) if code=='primary'else 27.+53.*U[:,3]
    alpha=curve(code,pos,d['multi'],beta,U[:,3],U[:,4])
    motion=(alpha-F[:,None])*pos
    # Compare the apparent proper motion of the binary centre to that of
    # the resolved B and C components predicted at epoch 2017.5.
    tab=[];details=[];save0={}
    for label,mask in train.items():
        m=Metric(d,mask,pa,code)
        l=np.concatenate([logsumexp(m.values(motion[i:i+4096]),axis=1)for i in range(0,n,4096)])
        w=np.exp(l-logsumexp(l))
        c=w.cumsum();a=(rng.random()+np.arange(size))/size
        take=np.searchsorted(c/c[-1],a);rng.shuffle(take)
        fs=F[take];qq=h[take];z=motion[take]
        sd=np.hypot(.20,d['sd'])
        result=nuisance(d,pa,m,label,mask,z,sd,rng)
        pars,pm,parallax,jitter,err=result
        vel=predict(qq,np.array([0.]),True)[:,0]
        shift=fs[:,None]*vel
        mB=pm-shift;mC=mB+vel
        values=np.c_[pm,mB,mC,vel,parallax,jitter,fs,beta[take],width[take]]
        keys='muE muN pmBE pmBN pmCE pmCN relE relN parallax jitter F beta width'.split()
        row=dict(key='w02',tag=tag,code=code,setup=setup,rep=rep,seed=seed,fold=label,draws=n,nobs=sum(mask),
                 ln=normalize(l),ess=1./(w@w),peak=max(w))
        wt=np.full(size,1./size)
        for k,x in zip(keys,values.T):qstats(row,k,x,wt)
        if label=='in':
            save0.update(pm=pm,pars=pars,M=qq,beta=beta[take],F=fs,jitter=jitter,width=width[take],ix=ix[take])
        tab.append(row)
        sigma=np.hypot(sd[None,:],jitter[:,None])
        for j in np.flatnonzero(~mask if label!='in'else np.ones(len(t),bool)):
            if label!='in'and not use[j]:continue
            test=err[:,j]
            ll=logsumexp(-.5*((test/sigma[:,j])**2+np.log(T))-np.log(sigma[:,j]))-np.log(size)
            item=dict(key='w02',tag=tag,code=code,setup=setup,rep=rep,fold=label,transit=d['transit'][j],t=t[j],
                      multi=int(d['multi'][j]),blend=int(d['blend'][j]),agis=int(d['used'][j]),use=int(use[j]),sigma=sd[j],
                      lpd=ll,z=np.mean(test)/np.sqrt(np.mean(sigma[:,j]**2)+np.var(test)))
            for k,val in [('res',test),('delta',pos[take,j]),('fraction',alpha[take,j]),('change',alpha[take,j]*pos[take,j])]:
                qstats(item,k,val,wt)
            details.append(item)
    calc=SW/'post';calc.mkdir(exist_ok=True)
    file=f'{tag}_{code}_{setup}_{rep}'
    save(calc/f'pm_{file}.csv',tab);save(calc/f'scans_{file}.csv',details)
    np.savez_compressed(BASE/f'{file}.npz',**save0)
    print(file,*[round(tab[0][k+'50'],4)for k in keys],flush=True)
if __name__=='__main__':
    tag,codes,setups,power=sys.argv[1:5]
    g=list(product(codes.split(','),setups.split(',')))
    j,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(g))
    new(tag,*g[i],j,int(power))
