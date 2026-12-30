"""Rank the conditional J1316 signal under paired time shifts.

Marginal signal estimates preserve the actual noise ratios. Each draw
uses one sector shift for both cycles, every shape and every channel.
Use held-out epochs and new sectors separately. The controls overlap,
so the empirical rank describes a finite set of observing conditions.
"""
from reopen_shift import *
import zlib
PARTS={
    'new':(1,62,63,64,65),
    'middle':(62,63,64,65),
    'high_full':(1,62,63),
    'old':(0,13,14,113,115,116),
    'seen':(0,13,14,113,114,115,116),
    'without76':(0,1,13,14,62,63,64,65,113,114),
    'all':(0,1,13,14,62,63,64,65,113,114,115,116),
    'late':(113,114,115,116),
    'early':(0,1,13,14)}
CHANNELS=['B','D','BminusD','Bfield','N','Bboth','Bsmall','Bcurve']
def noise(z):
    # Empirical scale of a matched filter after the per-exposure noise
    # and extrapolation errors have already been propagated to each date.
    mu=np.median(z,axis=0);rms=np.mean((z-mu)**2,axis=0)**.5
    return mu,rms
def load_sector(s,m,b,tag):
    j=specs().index((s,m,b))
    with np.load(R/tag/f'pair_{j:02d}.npz')as z:
        assert z['mode']==m and z['s']==s and z['base']==b
        offset=z['offset'];i=np.flatnonzero(offset==0.)
        assert len(i)==1 and len(offset)>25
        assert list(z['labels'])==['A','B','C','D','N','Bboth','Bsmall','Bcurve']
        assert list(z['shape'])==SHAPES
        use=offset!=0
        q=SimpleNamespace(n=z['cycles'],s=s,offset=offset[use],meta=z['meta'],step=z['step'],
                           fine=z['anchor'],sd=z['sd'],cover=z['coverage'])
        a=z['raw'];e=z['sigma']
        assert np.isfinite(a).all()and np.min(e)>0.
        q.near=z['meta'][use,:,0]/z['meta'][i[0],:,0]
        norm=a/e[...,None]
        ref=norm[use].reshape(-1,len(SHAPES),8)
        t0=np.zeros((len(SHAPES),8,len(CHANNELS)))
        coeff=[]
        for p in range(len(SHAPES)):
            for k,g in enumerate(CHANNELS):
                if g=='BminusD':target=1;sites=[3]
                elif g=='Bfield':target=1;sites=[0,2,3]
                else:target=list(z['labels']).index(g);sites=[]
                t0[p,target,k]=1.
                if sites:
                    v=regress(ref[:,p,target],ref[:,p,:][:,sites])
                    t0[p,sites,k]=-v
        projected=lambda y:np.einsum('uijk,jkl->uijl',y,t0)
        x=projected(norm)
        q.forecast=projected(q.fine/q.sd[...,None])
        q.mu,q.scale=noise(x[use])
        assert np.min(q.scale)>0.
        q.amp=(x[i[0]]-q.mu)*e[i[0],:,:,None]
        q.error=q.scale*e[i[0],:,:,None]
        q.obs=q.amp/q.error
        q.z=(x[use]-q.mu)/q.scale
        q.coef=t0
        q.orig=a[i[0]]
        q.ang=(q.forecast-q.mu)/q.scale
        q.kernel=q.scale*q.sd[...,None]
        assert np.max(abs(q.ang[16]-q.obs))<1.e-5
    return q
def fixed(terms,lab,draws,rng,rule):
    # Hold the inverse-error weights of the tested events fixed.
    # The pseudo-observations at other dates enter as studentized losses.
    pool={}
    for q in terms:
        diff=np.abs(np.log(q.near)).mean(1)
        if rule=='all':ok=np.arange(len(diff))
        elif rule=='noise':ok=np.argsort(diff)[:max(20,len(diff)//4)]
        pool[q.s]=rng.choice(ok,draws,replace=True)
    rows=[]
    for sample,cycles in PARTS.items():
        per=[];mean=[];sigma=[];timings=[]
        for q in terms:
            good=np.isin(q.n,cycles)
            if not any(good):continue
            wt=1./q.error[good]
            mean.append((q.obs[good]*wt).sum(0))
            sigma.append((wt**2).sum(0))
            val=(q.z[:,good]*wt[None]).sum(1)
            per.append(val[pool[q.s]])
            timings.append(len(np.unique(pool[q.s])))
        A=np.array(mean);V=np.sum(sigma,0)
        # Direct calculation of the exact one-sided sign frequency at
        # sector level, retaining each pair of event times together.
        signs=np.array(list(product([-1.,1.],repeat=len(A))))
        test=np.sum(A,0)
        flip=np.einsum('jk,kil->jil',signs,A)
        p_sign=np.mean(flip>=test-1.e-10,0)
        sd=V**(-.5);score=test*sd
        v=np.sum(per,0)*sd
        p=lambda x,y:(1.+np.count_nonzero(x>=y))/(len(x)+1.)
        for i,h in enumerate(SHAPES):
            for j,k in enumerate(CHANNELS):
                y=score[i,j]
                z=v[:,i,j]
                q95=np.quantile(z,.95)
                rows.append(dict(**lab,rule=rule,group=sample,cycles=len(cycles),sectors=len(A),shape=h,channel=k,
                       n=draws,min_offsets=min(timings),max_offsets=max(timings),
                       loss=y*sd[i,j],err=sd[i,j],z=y,covariance_err=np.std(z)*sd[i,j],mean=np.mean(z),q95=q95,
                       fixed=p(z,y),profile=p(v[:,:,j].max(1),y),any_site=p(v.max((1,2)),y),
                       signs=len(signs),sign_tail=p_sign[i,j],positive=sum(A[:,i,j]>0)))
    return rows
def predictions(terms,lab):
    # Timing sensitivity. Allow up to two hours at the beginning
    # and end of the time series. Use the first and last clock
    # coordinates to interpolate a shift at every intervening cycle.
    a=np.linspace(-2.,2.,17)/24.
    lo,hi=[u.ravel()for u in np.meshgrid(a,a,indexing='ij')]
    j0=len(lo)//2
    assert lo[j0]==hi[j0]==0.
    num=[];den=[];ns=[];truth=[]
    for q in terms:
        for l,c in enumerate(q.n):
            u=lo+(hi-lo)*(c/116.)
            def lin(m):
                x=np.clip(np.searchsorted(q.step,u,side='right')-1,0,len(q.step)-2)
                y=(u-q.step[x])/(q.step[x+1]-q.step[x])
                m0=m[x,l];m1=m[x+1,l]
                return m0*(1.-y[:,None,None])+m1*y[:,None,None]
            with np.errstate(invalid='ignore'):
                H=lin(1./q.kernel**2);B=lin(q.ang/q.kernel)
            num.append(B);den.append(H);ns.append(c);truth.append(q.amp[l])
    num=np.stack(num);den=np.stack(den);truth=np.stack(truth)
    assert np.max(abs(num[:,j0]/den[:,j0]-truth))<1.e-5
    out=[];tests={'seen':['new','middle','high_full'],'old':['new','middle','high_full'],'early':['middle','late'],'late':['middle','early']}
    for g,els in tests.items():
        subset=np.isin(ns,PARTS[g]);N=num[subset].sum(0);H=den[subset].sum(0)
        for j,k in enumerate(CHANNELS):
            for clock in ['nominal','drift']:
                for name in ['box','circular','slow','long','select']:
                    g0=np.maximum(N[:,:,j],0.)**2/H[:,:,j]
                    if name!='select':g0[:,np.arange(4)!=SHAPES.index(name)]=-np.inf
                    if clock=='nominal':g0[np.arange(len(g0))!=j0]=-np.inf
                    ii,h=np.unravel_index(np.nanargmax(g0),g0.shape)
                    amp=max(N[ii,h,j],0.)/H[ii,h,j]
                    period=P14+(hi[ii]-lo[ii])/116.
                    for test in els:
                        take=np.isin(ns,PARTS[test]);assert not any(take&subset)
                        nt=num[take,ii,h,j];ht=den[take,ii,h,j]
                        use=np.isfinite(nt+ht)
                        assert any(use)
                        S=nt[use].sum();W=ht[use].sum()
                        gain=2.*amp*S-amp*amp*W
                        out.append(dict(**lab,training=g,testing=test,channel=k,clock=clock,request=name,shape=SHAPES[h],
                             left_h=24.*lo[ii],right_h=24.*hi[ii],period=period,train=int(sum(subset)),train_loss=amp,
                             train_sd=H[ii,h,j]**(-.5),train_power=g0[ii,h],n_test=int(sum(take)),used=sum(use),
                             loss=S/W,error=W**(-.5),test_z=S/np.sqrt(W),gain=gain,
                             positive=sum(nt[use]>0.),predicted=sum(2.*amp*nt[use]>amp*amp*ht[use])))
    return out
def run(dest,src,job,draws):
    mode,base=specs()[job][1:]
    data=[load_sector(s,mode,base,src)for s in SECT]
    seed=zlib.crc32(str(['pairs',dest,src,mode,base]).encode())
    lab=dict(mode=mode,base=base,seed=seed)
    rng=np.random.default_rng(seed)
    test=[r for k in ['all','noise']for r in fixed(data,lab,draws,rng,k)]
    pred=predictions(data,lab)
    chk=[]
    for q in data:
        for l,c in enumerate(q.n):
            for ii,name in enumerate(SHAPES):
                j=CHANNELS.index('B')
                chk.append(dict(**lab,sector=q.s,cycle=c,shape=name,offsets=len(q.offset),raw=q.orig[l,ii,1],
                    mu=q.mu[l,ii,j],rms=q.scale[l,ii,j],loss=q.amp[l,ii,j],error=q.error[l,ii,j],
                    info=np.min(q.kernel[:,l,ii,j]),near=np.min(abs(q.near[:,l]-1.))))
    root=R/dest;root.mkdir(exist_ok=True)
    for name,d in [('results',test),('predict',pred),('verification',chk)]:
        save(root/f'{name}_{job}.csv',d)
    print(mode,base,draws,len(test),len(pred),len(chk))
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(os.getenv('SLURM_ARRAY_TASK_ID',0)),int(sys.argv[3]))
