"""Use the stationary spectrum to set the scale of variable lines.

Separate the whitened data into orthogonal time-mean and residual
components, or remove a larger common time basis. For each orbit and
spectrum, compare the physical projected variability to its suppression
at identical stationary profile. Condition the injections on the
stationary data alone, including line depth, systemic RV, node and
relative line weight. Block multipliers use only the residuals.
"""
from blend_null import *
from scipy.special import ndtri,log_ndtr
def total(lib,u,v,vel,f):
    E=Engine(lib,step=vel[1]-vel[0],nodes=vel)
    E.validate()
    R,Q=[np.repeat(x,len(f),axis=0)for x in (u,v)]
    x,y,h,z=E.raw(R,Q,np.tile(f,len(u)))
    assert np.max(abs(h))<1.e-8
    return [t.reshape(len(u),len(f),-1)for t in (x,y)]
def conditional(a0,b0,c,d,fac=1.):
    return logsumexp(margin(a0[:,None]+d*fac,b0[:,None]+fac**2*c[:,None]),axis=0)-logsumexp(margin(a0,b0))
def amp_stats(a,b,w):
    r=.55**-2
    sd=(r+b)**-.5;t=(a+r)*sd
    inv=np.exp(-.5*t*t-.5*np.log(2.*np.pi)-log_ndtr(t))
    mean=sd*(t+inv)
    var=sd**2*(1.-inv*(t+inv))
    assert min(var)>-1.e-6
    mu=w@mean
    return mu,np.sqrt(w@(var+(mean-mu)**2))
def random_amplitude(rng,j,a,b,n):
    r=.55**-2;sd=(r+b[j])**-.5;t=(a[j]+r)*sd
    # Use survival probabilities to avoid cancellation near zero.
    u=rng.random(n)
    return sd*(t-ndtri(ndtr(t)*u))
def flat(z,I):return z[I].reshape((-1,)+z.shape[3:])
def checks(C,u,v,f,vel,A,B,d,c):
    m=0.;eps=0.
    for j in [0,3,4,5,6]:
        # Independent direct split at selected points of the velocity grid.
        ix=np.array([18,len(vel)//2+2,len(vel)-16])
        y=vel[ix,None]
        x=[]
        for i,r in enumerate([u,v]):
            vel0=r[j]+y
            z=C.term(template(C.lib.refs[i],C.lib.h[i],vel0.ravel())).reshape(len(y),C.lib.n,-1)
            x.append(z/C.lib.scale[:,None])
        t=(1.-f[:,None,None,None])*x[0]+f[:,None,None,None]*x[1]
        W=C.Q@C.Q.T
        def check(proj,b,z):
            l=proj@t
            a=np.einsum('...ij,ij->...',l,C.Y)
            e=np.sum(l*l,axis=(2,3))
            return max(np.max(abs(a-b)),np.max(abs(e-z)))
        q=d[j][:,ix].sum(-1);r=c[j][:,ix]
        eps=max(eps,check(C.P,q,r),check(W,A[j][:,ix]-q,B[j][:,ix]-r))
    assert eps<.012,eps
    assert min((B-c).ravel())>-.001
    return eps
def drawbank(C,u,v,vel,f,a0,b0,c,d,idx,w,n,seed):
    # Single library of noiseless projected velocity patterns. For
    # duplicated nodes evaluate each spectrum only once. Tiling bounds
    # the peak memory even with ~100 visits and 919 spectral bins.
    rng=np.random.default_rng(seed)
    j=rng.choice(len(w),n,p=w)
    amp=random_amplitude(rng,j,a0,b0,n)
    assert np.isfinite(amp).all()and min(amp)>0.
    def profiles_on(t):
        l,p,r=idx[:,t]
        V=vel[r,None]
        A=C.model(V+u[l],0);B=C.model(V+v[l],1)
        return ((1.-f[p,None,None])*A+f[p,None,None]*B).reshape(len(t),-1)
    i,rev=np.unique(j,return_inverse=True)
    V=np.empty((len(i),C.lib.n*C.n),dtype='f4')
    for k in range(0,len(i),24):
        V[k:k+24]=profiles_on(i[k:k+24])
    H=np.empty((len(w),len(i)))
    check=0.
    for k in range(0,len(w),32):
        z=np.arange(k,min(len(w),k+32))
        h=profiles_on(z)
        q=h.reshape(len(z),C.lib.n,C.n)
        r=np.sum(q*C.pixels[None],axis=-1)
        check=max(check,np.max(abs(np.sum(h*h,axis=1)-c[z])),np.max(abs(r-d[z])))
        H[z]=h.astype('f4')@V.T
    check=max(check,np.max(abs(H[i,np.arange(len(i))]-c[i])))
    assert check<.0008,check
    return H[:,rev]*amp,amp,j,check
def assess(tag,src,key,mask,method,vis,ii,groups,blocks,n):
    num=configs(key)[ii];pair=grid(key)[num]
    name=f'{key}_{mask}_{method}_{vis}_{num}'
    lib=Library(key,pair,mask,'main',vis,step=1.)
    C=Contrast(lib,method)
    assert C.maxlost==0 and len(pieces(mask))==1
    g,i,l=medoid(key,lib);u,v=profiles(g,i)
    root=F/src
    with np.load(root/f'profile_{name}.npz')as z:
        f=z['f'];vel=z['v'];d=z['d'];c=z['norm'];hat=z['hat']
        assert np.array_equal(z['t'],lib.t)and np.max(abs(hat-C.hat))<1.e-7
    assert np.max(abs(f-fractions(key)))<1.e-9
    A,B=total(lib,u,v,vel,f)
    err=checks(C,u,v,f,vel,A,B,d,c)
    A0=A-d.sum(-1);B0=B-c
    S=margin(A0,B0);T=margin(A,B)
    scores=collapse(T);ref=collapse(S)
    if method=='base':
        tab=rd(root/f'full_{name}.csv')
        d0=max(abs(scores[r['model']]-float(r['log'])) for r in tab)
        assert d0<1.e-5,d0
        err=max(err,d0)
    ix=np.indices(A.shape)
    output=[];griddata=[];power=[];bank={}
    for label in groups.split(','):
        I=GROUPS[label];indices=ix[:,I].reshape(3,-1)
        s=flat(S,I);w=np.exp(s-logsumexp(s))
        a,b,c0,d0=[flat(z,I)for z in (A0,B0,c,d)]
        x=d0.sum(-1)
        p=vel[indices[2]];z=f[indices[1]]
        mu,dev=amp_stats(a,b,w)
        val=scores[label]-ref[label]
        d1=conditional(a,b,c0,x[:,None])[0]
        assert abs(val-d1)<2.e-6
        lab=dict(tag=tag,source=src,key=key,pair=pair,num=num,mask=mask,method=method,vis=vis,
                   model=label,nvis=lib.n,pixels=C.n,checked=err)
        info=dict(**lab,stat=ref[label],total=scores[label],ln=val,amplitude=mu,unc=dev,
                relative=scores[label]-scores['null'],depth=w@z,vel=w@p,edge=w@(abs(p)>82.),
                first=w@(indices[0]==I[0]),ess=1./(w@w),scale=mu*np.sqrt(w@c0))
        qstats(info,'v',p,w)
        output.append(info)
        print(key,label,'line scale',round(mu,4),round(dev,4),'variable',round(val,4),'norm',round(info['scale'],3),flush=True)
        if label=='null':continue
        scales=np.linspace(-2.,2.,161)
        L=conditional(a,b,c0,x[:,None],scales)
        for z,h in zip(scales,L):griddata.append(dict(**lab,scale=z,ln=h))
        if not n:continue
        seed=zlib.crc32(('line_templates_'+key+'_'+label+'_'+str(num)+'_'+mask+'_'+method).encode())
        H,amp,j,vcheck=drawbank(C,u,v,vel,f,a,b,c0,d0,indices,w,n,seed)
        sn=amp*np.sqrt(c0[j])
        for kind in blocks.split(','):
            seed0=zlib.crc32(('rv_neutral_33_'+kind+'_'+key+'_'+vis).encode())
            sign,ngroup=resample(lib.t,n,seed0,kind)
            null=[];inject=[]
            z=d0/np.sqrt(1.-hat)
            for k in range(0,n,192):
                use=slice(k,k+192)
                y=z@sign[:,use]
                null.append(conditional(a,b,c0,y))
                inject.append(conditional(a,b,c0,y+H[:,use]))
            y,h=np.concatenate(null),np.concatenate(inject)
            low,high=np.percentile(y,[95.,99.])
            for option,distr in [('null',y),('signal',h)]:
                name0=label+'_'+option+'_'+kind
                bank[name0]=distr.astype('f4')
                m=int(sum(distr>=val));l=int(sum(distr<=val))
                r=dict(**lab,block=kind,kind=option,seed=seed,noise=seed0,n=n,ngroup=ngroup,
                  injection=vcheck,ln=val,gt=m,lt=l,pupper=(m+1.)/(n+1.),plower=(l+1.)/(n+1.),
                  mean=np.mean(distr),median=np.median(distr),sd=np.std(distr),snr=np.median(sn),t05=low,t01=high,
                  rate05=np.mean(distr>=low),rate01=np.mean(distr>=high),positive=np.mean(distr>0.))
                for level,q in zip([1,5,16,84,95,99],np.percentile(distr,[1.,5.,16.,84.,95.,99.])):r['q%02d'%level]=q
                power.append(r)
    dest=F/tag;dest.mkdir(exist_ok=True)
    for k,rows in [('score',output),('level',griddata),('test',power)]:
        if rows:save(dest/f'{k}_{name}.csv',rows)
    if bank:np.savez_compressed(dest/f'conditional_{name}.npz',**bank)
if __name__=='__main__':
    tag,src,keys,masks,methods,vis,ids,groups,blocks,n=sys.argv[1:11]
    cases=list(product(keys.split(','),masks.split(','),methods.split(','),vis.split(','),map(int,ids.split(','))))
    assess(tag,src,*cases[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],groups,blocks,int(n))
