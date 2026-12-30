"""Independent tempering of B from 0 and from A in G 239-25.

No samples from an existing B fit are needed. Use the latest A fits
with their alternative stellar periods. Smooth orbital coordinates
on the full prior cube. The Moon amplitude density has support over
the whole proposal and is normalized with respect to this cube.
"""
from marginal_bridge import *
import time
def mass_range(h):
    pos,a,w=h.h.bound[-1]
    assert pos==21 and w>np.log(100.)
    x=np.log(np.array([.0009,.111])*np.cbrt(.09)*92./a)/w
    # A compact independence proposal, mixed with the original cube.
    v=np.clip(x,.002,.998)
    assert v[1]>v[0]
    return v
def moon_draw(size,rng,window,uniform):
    x=rng.random((size,7))
    if not uniform:
        ok=rng.random(size)>.25
        a,b=window;x[ok,3]=a+(b-a)*x[ok,3]
    return x
def moon_log(u,window,uniform):
    if uniform:return np.zeros(len(u))
    a,b=window
    return np.log(.25+(.75/(b-a))*((u[:,-4]>=a)&(u[:,-4]<b)))
def shuffle(U,other,key,j,pilot0,rng,window):
    n,d=U.shape;angles=[2,d-5,d-2,d-1]+([13,16,17] if j else [])
    r=np.zeros(n)
    if key=='birth':
        x=U.copy()
        x[:,-7:]=moon_draw(n,rng,window,False)
        r=moon_log(U,window,False)-moon_log(x,window,False)
    elif key in ('period','phase','signal','guide','orient'):
        assert j==1
        x=proposal(U,key,pilot0,rng,3)
        if key=='guide':
            k=np.all((x>0.)&(x<1.),axis=1)
            r[k]=pilot0.logq(U[k,11:18])-pilot0.logq(x[k,11:18])
    elif key in ('linear','cube','inner'):
        x=U.copy()
        s=rng.choice([.005,.024,.09,.30,.68],size=(n,1))
        i={'linear':slice(6,11),'cube':slice(None),'inner':slice(-7,None)}[key]
        x[:,i]=ndtr(np.sqrt(1.-s**2)*ndtri(U[:,i])+s*rng.normal(size=U[:,i].shape))
    elif key=='sweep':
        x=U.copy()
        s=np.exp(rng.uniform(np.log(.006),np.log(.38),(n,1)))
        x[:,-7:]+=s*rng.normal(size=(n,7))*[.12,.9,1.,.5,1.,1.,1.]
    else:
        p={'orb':slice(0,11),'wide':slice(0,4),'all':slice(None),'moon':slice(-7,None),
               'jitter':slice(4,6),'nuisance':slice(4,11)}[key]
        x=U.copy()
        a=rng.integers(len(other),size=n)
        b=(a+rng.integers(1,len(other),size=n))%len(other)
        l=U[:,p].shape[1]
        s=2.38/np.sqrt(2.*l)*rng.choice([.2,.55,1.,1.52],(n,1))
        x[:,p]+=s*(other[a,p]-other[b,p])+1.e-7*rng.normal(size=(n,l))
    x[:,angles]%=1.
    return x,r
def move(U,lo,hi,g,h,law,rng,level,nmoves,pilot0,window,uniform):
    n=len(U);ix=np.arange(n)
    codes=['birth','orb','moon','inner','wide','sweep','linear','jitter','birth','all','moon','inner',
           'nuisance','sweep','orb','cube','birth','wide','sweep','linear']
    if g.j:codes+=['guide','period','phase','orient','signal','guide']
    start=int(rng.integers(len(codes)))
    de_keys={'orb','wide','all','moon','jitter','nuisance'}
    stays={'birth','moon','sweep','inner'}
    acc=defaultdict(int);calls=defaultdict(int)
    for k in range(nmoves):
        key=codes[(start+k)%len(codes)]
        split=np.array_split(rng.permutation(n),2) if key in de_keys else [ix]
        for i,z in enumerate(split):
            V,prop=shuffle(U[z],U[split[1-i]] if key in de_keys else None,key,g.j,pilot0,rng,window)
            calls[key]+=len(z)
            good=np.all((V>0.)&(V<1.),axis=1)
            idx=z[good];V=V[good];prop=prop[good]
            if len(idx)==0:continue
            H=h(V,law)
            take=np.isfinite(H)
            idx=idx[take];V=V[take];H=H[take];prop=prop[take]
            if len(idx)==0:continue
            if level==1.:lh=H-hi[idx]
            else:
                G=lo[idx] if key in stays else g(V[:,:-7],law)
                ratio=moon_log(V,window,uniform)-moon_log(U[idx],window,uniform)
                lh=level*(H-hi[idx])+(1.-level)*(G-lo[idx]+ratio)
            ok=np.log(rng.random(len(lh)))<lh+prop
            u=idx[ok]
            U[u]=V[ok];hi[u]=H[ok]
            if level!=1.:lo[u]=G[ok]
            acc[key]+=len(u)
    return {'accept_'+k:acc[k]/calls[k] for k in calls}
def partial(U,p,A,weights):
    q=A[:,11];per=p[:,21];m=A[:,4]
    ans={}
    for k,x in dict(q=q,P=per,m=m,e=p[:,22],alpha=p[:,24],mb=A[:,2],ma=A[:,1],plx=A[:,5],jitterB=p[:,5]).items():
        for t,y in zip(['05','16','50','84','95'],sr.quantile(x,weights)):ans[k+t]=y
    ans.update(below80=weights@(A[:,2]<80.),heavy=weights@(m>4.),outside=weights@(q>.09))
    for l in range(6):
        a,b=np.geomspace(.001,.10,7)[l:l+2]
        ans['part'+str(l)]=weights@((q>=a)&(q<b))
    assert abs(sum(ans['part'+str(l)] for l in range(6))-1.)<1.e-9
    return ans
def run(c,j,r,law,n,moves,trial,uniform,name0):
    start=time.time()
    seed=sr.seed(c+law+str(uniform)+name0,j,r,717235)
    g,h=Score(c,j),Score(c,j+2)
    assert g.dim+7==h.dim
    window=mass_range(h)
    rng=np.random.default_rng(seed)
    X,L,parent,lnA,lowpred,old=pull(g,r,law,rng,n,'guide')
    src=np.arange(len(X))
    if len(X)!=n:src=rng.choice(len(X),n,replace=len(X)<n)
    X=X[src];lo=L[src];ids=parent[src]
    pilot0=pilot(c,1,r,law,int(trial)) if j else None
    V=moon_draw(n,rng,window,uniform)
    U=np.c_[X,V];hi=h(U,law)
    ok=np.isfinite(hi)
    p=moon_log(U,window,uniform)
    raw=np.where(ok,hi-lo-p,-np.inf)
    direct=logsumexp(raw)-np.log(n)
    s=norm(raw)
    check=lambda u,v:np.max(abs(u-v))
    valid=ok.nonzero()[0][:30]
    assert len(valid)==30
    err=check(g(U[valid,:-7],law),lo[valid])
    assert err<1.e-6
    assert check(g.param(U[valid,:-7])[:,:21],h.param(U[valid])[:,:21])<1.e-6
    # The data likelihood in each physical model carries the
    # log-amplitude normalization and the physical fraction veto.
    enter=np.log(ok.mean())
    delta=enter;lo=lo[ok];hi=hi[ok];ids=ids[ok];U=U[ok]
    lev=0.;logrows=[];u0=np.exp(-p)
    key=dict(case=c,j=j,edge='AB_A'if j else 'B0',rep=r,law=law,n=n,moves=moves,uniform=int(uniform),test=int(trial),seed=seed,
          lower=window[0],upper=window[1],prediction=lowpred,lnA=lnA,low_eff=old,err=err,enter=enter,unit=u0.mean(),unit_se=u0.std()/np.sqrt(n),
          direct=direct,direct_eff=1./(s@s),direct_peak=s.max())
    while lev<1.:
        ratio=hi-lo-moon_log(U,window,uniform)
        nxt=next_level(ratio,lev,.81)
        w=(nxt-lev)*ratio
        k=logsumexp(w)-np.log(len(U));delta+=k
        sel=resample(norm(w),n,rng)
        U=U[sel];lo=lo[sel];hi=hi[sel];ids=ids[sel]
        props=move(U,lo,hi,g,h,law,rng,nxt,moves,pilot0,window,uniform)
        logrows.append(dict(**key,step=len(logrows),start=lev,end=nxt,inc=k,ln=delta,ess=fraction(w),
                     **history(ids),**props,seconds=time.time()-start))
        lev=nxt
        print(c,j,r,law,lev,delta,history(ids),time.time()-start,flush=True)
        assert len(logrows)<75
    G=g(U[:,:-7],law);F,P,A,B,q,corr=reward(h,U,law,96,True)
    dx=check(hi,F);err=check(F,h(U,law,160))
    assert dx<1.e-6 and err<.0002 and corr<1.e-5
    cover=np.isfinite(G).mean()
    assert cover>.995
    joint=delta-np.log(cover)
    # Check that the high endpoint agrees with bridge sampling from
    # the original baseline and an independent B prior.
    f=h(np.c_[X,rng.random((len(X),7))],law)-L[src]
    v=F-G
    y,o,w1,w2=solve(f,v)
    mm=partial(U,P,A,np.full(len(U),1./len(U)))
    row=dict(**key,**history(ids),cover=cover,split=joint-y,bar=y,overlap=o,score_err=dx,dense_err=err,corr=corr,
             ln=joint,BF=np.exp(joint),**mm,elapsed=time.time()-start,steps=len(logrows))
    if j:
        t=stats(U,P,A,np.full(len(U),1./len(U)))
        row.update({'star_'+k:v for k,v in t.items()})
    base=name0+'_'+name(c,j,r,law,'void')
    root=out/('check'if trial else 'moon')
    root.mkdir(exist_ok=True)
    if not trial:
        f=M/'moon';f.mkdir(exist_ok=True)
        np.savez_compressed(f/(base+'.npz'),U=U,P=P,A=A,F=F,ids=ids,seed=seed,ln=joint,branch=q)
    write(root/('mpath_'+base+'.csv'),[row])
    write(root/('mlevel_'+base+'.csv'),logrows)
if __name__=='__main__':
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    tag,n,moves,shift,label=sys.argv[1:]
    r,x=divmod(ix,8)
    run(hd.bases[x%2],x//2%2,int(shift)+r,['none','bad200'][x//4],int(n),int(moves),tag=='check',r%2==1,label)

