"""Check both paths to AB within each stellar frequency window.

Build a proposal for the stellar orbit from *other* realizations. Compare
orbit addition and removal on the same physical outer coordinates. Check
the conditional RV likelihood and an integration over all RV jitter and
red-noise parameters. Finally perform an independent moon insertion on
the common prior cube of each restricted stellar orbit fit.
"""
from rv_cubature import *
import stellar_bands as sb
from stellar_proposal import BandGuide
from ratio import drop,insert,ratio,expit,brentq

def training(m,b,r,rng,reps):
    n=m.nw
    sets=[]
    for rep in reps:
        if rep==r:continue
        for j in (1,3):
            p,t=sb.inputA(b,rep,j)
            with np.load(p) as f:
                w=probability(f['lw'])
                sets.append(f['x'][resamp(w,1600,rng),n:n+7])
    assert sets
    return np.vstack(sets)

def drawparent(m,g,b,r,j,N,rng):
    if j%2:
        p,t=sb.inputA(b,r,j)
        with np.load(p) as f:
            W=probability(f['lw']);X=f['x'];M=f['meta']
    else:X,M,W,t=reference(m,g,r,j)
    ids=resamp(W,N,rng)
    return X[ids],M[ids],ids,t

def distill(v,w,F,R,ix,iy):
    # Individual histories are normalized on their own side. The same
    # sample may occur repeatedly through systematic resampling.
    a=probability(F);b=probability(R)
    def obj(z):return a@expit(v-z)-b@expit(z-w)
    assert np.isfinite(v).any() and np.isfinite(w).any()
    x=brentq(obj,-300.,300.,xtol=1.e-10)
    l=a*expit(v-x);r=b*expit(x-w)
    overlap=l.sum()+r.sum()
    if overlap<1.e-14:raise ValueError('no overlap')
    def diag(t,idx):
        w=np.bincount(idx,weights=t/t.sum())
        return ess(w),max(w)
    ef,pf=diag(l,ix);er,pr=diag(r,iy)
    bf,cf=diag(a,ix);br,cr=diag(b,iy)
    a0=logsumexp(F)-np.log(len(F));a1=logsumexp(R)-np.log(len(R))
    imp=logsumexp(v+F)-logsumexp(F)
    # Inverse importance can be biased if the two measures do not have
    # equal support. Never use it as an estimate of the Bayes factor.
    tmp=probability(v+F)
    return dict(ell=x,overlap=overlap,fwd=imp,imp_ess=ess(tmp),imp_peak=tmp.max(),
        LnLow=a0,LnHigh=a1,eff_f=ef,eff_r=er,peak_f=pf,peak_r=pr,
        bw_f=bf,bw_r=br,bpeak_f=cf,bpeak_r=cr)

def edge(m,g,b,r,j,N,rng,guide,noise,fine,info):
    n=m.nw
    lo=HOSTS[j];hi=HOSTS[j+1]
    data=[]
    err0=err1=err2=jacerr=0.
    for direction in (0,1):
        X,M,idx,t=drawparent(m,g,b,r,j+direction,N,rng)
        if direction:
            z=X[:,n:n+7].copy()
            ok=np.ones(N,dtype=bool)
            X0=drop(X,0,n);X1=X
        else:
            z,ok=guide.draw(N,rng)
            X0=X;X1=insert(X,z,0,n)
        logq=guide.logratio(z)
        assert np.isfinite(logq).all()
        if not direction:
            norm=np.mean(np.exp(-logq)*ok)
            jacerr=guide.verify(z[:256])
            assert abs(norm-1.)<.20,(b,norm)
        L0,H0=m.batch(X0,lo);L1,H1=m.batch(X1,hi)
        np.testing.assert_allclose(L1 if direction else L0,M[:,21],rtol=1.e-9,atol=1.e-5)
        assert (L0>-1.e90).all()
        if direction:assert (L1>-1.e90).all()
        ok&=L1>-1.e90
        checks=np.flatnonzero(ok)[:8]
        assert len(checks)>0
        # All duplicated coordinates are integrated once, but the
        # samples appearing in both expectation values keep their count.
        un,rev=np.unique(idx,return_index=True)[1],np.unique(idx,return_inverse=True)[1]
        y0=residual(m,X0[un],j)
        U=evaluate(noise,y0)[rev]
        J=np.flatnonzero(ok)
        if direction:
            # All source states are valid, including draws lying on
            # the upper side of a conditional Hill boundary.
            V=evaluate(noise,residual(m,X1[un],j+1))[rev]
        else:
            V=np.zeros_like(U)
            for ix in np.array_split(J,max(1,len(J)//512)):
                lp,lm,e,ci,O,om,ll=z[ix].T
                P=np.exp(lp)
                V0=design_rv(m.d['tr']-m.ref,P,e,ll)
                amp=speed(H0[ix,4],P,ci)*np.exp(lm)
                dv=(np.sin(om)[:,None]*V0[:,:,0]+np.cos(om)[:,None]*V0[:,:,1])*amp[:,None]
                V[ix]=noise.calc(y0[rev[ix]]-dv)
        delta=np.full((N,len(noise.labels)),-np.inf)
        # Integrate over RV nuisance terms only. The sky terms include
        # the original scan/interferometric likelihood and all priors.
        diff=H1[J]-H0[J]
        sky=diff[:,20]-.5*diff[:,[14,15,17,18]].sum(1)
        reconstructed=sky-.5*diff[:,[16,19]].sum(1)
        err0=max(err0,np.max(abs(L1[J]-L0[J]-reconstructed)))
        delta[J]=sky[:,None]+V[J]-U[J]-logq[J,None]
        simple=np.where(ok,L1-L0-logq,-np.inf)
        important=J[np.argsort(abs(delta[J,0]-np.median(delta[J,0])))[:8]]
        top=J[np.argsort(-delta[J,0])[:10]]
        sample=np.unique(np.r_[checks,important,top])
        A=residual(m,X0[sample],j);B=residual(m,X1[sample],j+1)
        err1=max(err1,abs(noise.calc(A)-U[sample]).max(),abs(noise.calc(B)-V[sample]).max())
        err2=max(err2,abs((fine.calc(B)-fine.calc(A))-(V[sample]-U[sample])).max())
        assert err0<1.e-5 and err1<1.e-5,(err0,err1)
        Z=V if direction else U
        data.append((idx,t,delta,simple,Z-Z[:,:1],ok.mean()))
    (ix,t0,v,s0,BF,good),(iy,t1,w,s1,BR,_)=data
    raw,rawov=ratio(s0,s1)
    direct=t1['logz']-t0['logz']
    z=info['prior']
    ans=[]
    nominal=None
    for i,label in enumerate(noise.labels):
        a=distill(v[:,i],w[:,i],BF[:,i],BR[:,i],ix,iy)
        if i==0:nominal=a['ell']
        via=nominal+a['LnHigh']-a['LnLow']
        stats=dict(info,link=('AB_B' if j else 'A0'),label=label,**a,via=via,dif=a['ell']-via,
            direct=direct,fixed=raw,fixed_overlap=rawov,prior_check=norm,jacerr=jacerr,
            identity=err0,velocity=err1,quadrature=err2,good=good,
            contribution=z*np.exp(a['ell']),alt_contribution=z*np.exp(via),
            nest_contribution=z*np.exp(direct+a['LnHigh']-a['LnLow']))
        if i==0:
            blocks=[ratio(v0,v1)[0] for v0,v1 in zip(np.array_split(v[:,i],8),np.array_split(w[:,i],8))]
            stats['split']=np.std(blocks,ddof=1)/np.sqrt(8.)
        print('edge',j,label,a['ell'],a['overlap'],a['eff_f'],a['eff_r'],direct,raw,stats['contribution'],flush=True)
        ans.append(stats)
    return ans

def moon(m,b,r,N,rng,info):
    # Same physical priors and full change of variables on a common
    # cube, even when the proposal charts differ between models.
    old=[]
    for j in (1,3):
        p,t=sb.inputA(b,r,j)
        with np.load(p) as f:
            W=probability(f['lw']);idx=resamp(W,N,rng)
            U=f['u'][idx]
            model=sb.Window(m,HOSTS[j],t['scale'],chart=f['chart'])
            L,X=model.batch(U,True)
            np.testing.assert_allclose(X,f['x'][idx],atol=1.e-7,rtol=1.e-9)
            old.append((idx,t,U,L,model))
    (ix,t,V,A,low),(iy,s,U,B,high)=old
    q=qmc.Sobol(7,scramble=True,seed=rng).random(N)
    v=high.batch(insert(V,q,1,m.nw))-A
    w=B-low.batch(drop(U,1,m.nw))
    z=np.zeros(N);a=distill(v,w,z,z,ix,iy)
    blocks=[ratio(f,r)[0] for f,r in zip(np.array_split(v,8),np.array_split(w,8))]
    print('moon',a,s['logz']-t['logz'],flush=True)
    return dict(info,link='AB_A',label='nominal',**a,split=np.std(blocks,ddof=1)/np.sqrt(8.),
                direct=s['logz']-t['logz'])

def main(b,r,tag,order,nr,nj,reps):
    a=time.time()
    seed=sb.idof(b,r,6)+int.from_bytes(hashlib.sha256(('bguide_'+tag).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    key,which,hd,l,h=sb.source(b)
    m,g=loadmodel(key,which,r);m.d['win']=b
    # An in-sample smoke test is permitted solely for execution checks.
    # No such test contributes to reported orbit integrals.
    assert len(reps)>=2 or tag.startswith('test')
    teach=training(m,b,r if len(reps)>1 else -1,rng,reps)
    p=BandGuide(teach,m.d['tr']-m.ref,l,h,speed,rng)
    N=2**order
    info=dict(hd=hd,key=key,case=which,band=b,rep=r,tag=tag,n=N,prior=sb.position(b),
            lo=l,hi=h,seed=seed,red=nr,jitter=nj,train=len(teach))
    print(info,flush=True)
    noise=Noise(m.d,hd,nr,nj)
    fine=Noise(m.d,hd,2*nr,2*nj)
    rows=[moon(m,b,r,N,rng,info)]
    for j in (0,2):
        rows.extend(edge(m,g,b,r,j,N,rng,p,noise,fine,info))
    for z in rows:z['seconds']=time.time()-a
    print('ok elapsed',time.time()-a,flush=True)
    write('abbar_'+tag+'_'+b+'_'+str(r),rows)
if __name__=='__main__':
    _,menu,tag,order,nr,nj,reps=sys.argv
    ids=list(map(int,reps.split(',')))
    a=menu.split(',')
    r,i=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(a))
    main(a[i],ids[r],tag,int(order),int(nr),int(nj),ids)
