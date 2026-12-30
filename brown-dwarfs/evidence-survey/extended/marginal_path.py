"""Integrate the orbit on A in G 239-25 via annealed particle paths.

Start at a posterior for no short signal on A, or for a short signal on
B alone. Add a normalized independence proposal, then temper its density
to the full normalized prior and likelihood. Outside-domain draws carry
zero weight. The final unrestricted moves check for any mass lost when
the lower model has zero density. Split-ensemble updates condition on the
opposite, stationary half for every differential evolution move.
"""
from marginal_guide import *
from scipy.special import ndtr
from collections import defaultdict
import time
M=HERE.parent/'outputs'/'marginal'
bands={'30':(29.84,30.34),'121':(120.4,122.8),'40':(40.25,40.95),'241':(235.,247.),
       '72':(71.4,73.3),'144':(142.3,146.8),'164':(161.5,166.5),'16':(15.6,16.6)}
def resample(w,n,rng):
    assert np.all(w>=0.) and np.isclose(w.sum(),1.)
    # Stratified, randomized order on both sides.
    z=rng.permutation(len(w));cs=np.cumsum(w[z]);cs[-1]=1.
    a=np.searchsorted(cs,(np.arange(n)+rng.random(n))/n)
    return rng.permutation(z[a])
def norm(w):
    return np.exp(w-logsumexp(w))
def fraction(w):
    t=norm(w)
    return 1./(len(w)*(t@t))
def next_level(r,r0,ess):
    if fraction((1.-r0)*r)>ess:return 1.
    a=r0;b=1.
    for i in range(30):
        c=.5*(a+b)
        if fraction((c-r0)*r)>ess:a=c
        else:b=c
    return b
def vfac(A):
    return -A[:,0]*np.log(30.)/3.+.5*np.log((1.-(2.*A[:,4]-1.)**2)/(1.-(.8*A[:,1])**2))
def proposal(U,k,pilot,rng,j):
    n,d=U.shape
    X=U.copy();angle=[2,13,16,17]+([20,23,24] if j==3 else [])
    if k=='guide':X[:,11:18]=pilot.draw(rng,n)
    elif k=='fresh':X[:,11:18]=rng.random((n,7))
    elif k=='orient':
        X[:,15:17]=rng.random((n,2))
        X[:,14]+=(vfac(U[:,11:18])-vfac(X[:,11:18]))/pilot.width
    elif k in ('period','phase'):
        if k=='period':
            step=np.exp(rng.uniform(np.log(.00002),np.log(.008),n))
            X[:,11]+=step*rng.standard_normal(n)
            X[:,13]+=pilot.epoch*.1*(30.**(-U[:,11])-30.**(-X[:,11]))
        else:
            s=np.exp(rng.uniform(np.log(.021),np.log(.25),n))
            X[:,17]+=s*rng.standard_normal(n)
            X[:,13]+=U[:,17]-X[:,17]
            X[:,12]+=s*rng.standard_normal(n)
        # Keep the velocity scale for a narrow shear, except when a
        # proposed eccentricity lies outside the cube and is rejected.
        ok=(X[:,12]>=0.)&(X[:,12]<=1.)
        X[ok,14]+=(vfac(U[ok,11:18])-vfac(X[ok,11:18]))/pilot.width
    elif k=='signal':
        s=np.exp(rng.uniform(np.log(.08),np.log(2.),(n,1)))
        X[:,11:18]+=s*rng.normal(size=(n,7))*[.00026,.060,.045,.02,.065,.18,.046]
    elif k in ('linear','cube','satellite'):
        pos={'linear':np.arange(6,11),'cube':np.arange(d),'satellite':np.arange(18,d)}[k]
        assert len(pos)
        s=rng.choice([.014,.08,.28,.75],size=(n,1))
        X[:,pos]=ndtr(np.sqrt(1.-s**2)*ndtri(U[:,pos])+s*rng.normal(size=(n,len(pos))))
    else:raise KeyError(k)
    X[:,angle]%=1.
    return X
def de(U,ref,k,rng,j):
    n,d=U.shape
    pos={'orbit':np.arange(11),'wide':np.arange(4),'amp':np.arange(12,18),'all':np.arange(d),
         'nuisance':np.arange(4,11),'moon':np.arange(18,d)}[k]
    assert len(pos)>0
    a=rng.integers(len(ref),size=n);b=(a+rng.integers(1,len(ref),size=n))%len(ref)
    step=2.38/np.sqrt(2.*len(pos))*rng.choice([.25,.6,1.,1.5],(n,1))
    X=U.copy()
    X[:,pos]+=step*(ref[a][:,pos]-ref[b][:,pos])+1.e-7*rng.normal(size=(n,len(pos)))
    angle=[2,13,16,17]+([20,23,24] if j==3 else [])
    X[:,angle]%=1.
    return X
def evolve(U,lo,hi,Q,g,h,law,pilot,alpha,nmoves,rng,start,guide=1.,dense=96):
    n=len(U);allid=np.arange(n)
    code=['guide','period','orbit','guide','signal','orient','wide','phase','guide','nuisance','linear','guide',
          'period','signal','orbit','guide','amp','guide','cube','phase','wide','signal','period','guide']
    if h.j==3:code+=['moon','satellite','moon','guide']
    groups={'orbit','all','nuisance','wide','moon','linear','satellite','cube'}
    moved=defaultdict(int);called=defaultdict(int)
    for i in range(nmoves):
        k=code[(i+start)%len(code)]
        isde=k in ('orbit','wide','amp','all','nuisance','moon')
        indices=[allid] if not isde else np.array_split(rng.permutation(n),2)
        for t,a in enumerate(indices):
            if isde:Z=de(U[a],U[indices[1-t]],k,rng,h.j)
            else:Z=proposal(U[a],k,pilot,rng,h.j)
            called[k]+=len(a)
            ok=np.all((Z>0.)&(Z<1.),axis=1)
            L=a[ok];Z=Z[ok]
            if not len(L):continue
            H=h(Z,law,dense)
            sel=np.isfinite(H)
            L=L[sel];Z=Z[sel];H=H[sel]
            if not len(L):continue
            P=pilot.logq(Z[:,11:18])
            if alpha==1.:r=H-hi[L]
            else:
                G=g(stripA(Z),law,dense) if k in groups else lo[L]
                r=alpha*(H-hi[L])+(1.-alpha)*(G-lo[L]+guide*(P-Q[L]))
            if k=='guide':r+=Q[L]-P
            step=np.log(rng.random(len(r)))<r
            moved[k]+=step.sum()
            a1=L[step];U[a1]=Z[step];hi[a1]=H[step];Q[a1]=P[step]
            if alpha!=1.:lo[a1]=G[step]
    return {k:moved[k]/v for k,v in called.items()}
def stats(U,p,m,w):
    out={}
    K=1.e3*T*KV*(p[:,17]/m[:,5])/p[:,14]*np.sqrt((1.-p[:,18]**2)/(1.-p[:,15]**2))
    for k,v in dict(P=p[:,14],e=p[:,15],K=K,alpha=p[:,17],primary=m[:,1],MB=m[:,2],mA=m[:,3],q=m[:,10]).items():
        for s,x in zip(['05','16','50','84','95'],sr.quantile(v,w)):out[k+s]=x
    for k,(a,b) in bands.items():out['period_'+k]=w@((p[:,14]>=a)&(p[:,14]<b))
    out['below80']=w@(m[:,2]<80.)
    out['ecc7']=w@(p[:,15]>.7)
    out['bound']=w@(m[:,10]<.00010)
    out['K5']=w@(K>=5.)
    return out
def reward(g,U,law,dense,cert=False):
    F,p,A,V=g(U,law,dense,True)
    assert np.isfinite(F).all()
    B=g.vel0(V,dense)
    ref=g.common(B)
    terms={}
    for k in ['none','all','bad200','trim','bad50','bad1000']:
        W=B+g.held(V,k,dense)
        cur=g.common(W)
        terms[k]=cur-ref
        if k==law:
            np.testing.assert_allclose(F,A[:,0]+cur,rtol=1.e-11,atol=1.e-7)
            weights=expit(W[:,0]-W[:,1])
    e=0.
    if cert:
        # Exact unknown-visit mixture on every branch of each final draw.
        for start in range(0,len(U),1024):
            ix=slice(start,start+1024)
            R=(hd.ys-V[ix,:,g.N:]*1.e3).reshape(-1,len(hd.ts))
            alt,_=hd.calc(R,hd.O,hd.es,dense,[200])
            correct=g.common(B[ix]+alt['200'].reshape(-1,2))-ref[ix]
            e=max(e,max(abs(correct-terms['bad200'][ix])))
            terms['bad200'][ix]=correct
    return F,p,A,terms,weights,e
def history(v):
    y=np.bincount(v);n=len(v)
    return dict(parents=(y>0).sum(),families=n*n/(y@y),big_family=y.max()/n)
def name(c,j,r,law,scheme):
    return sr.stamp(c,j,r)+'_'+law+'_'+scheme
def run(c,j,r,law,n,steps,scheme,tag):
    assert j in [1,3] and law in ('none','bad200','all','trim') and scheme in ('guide','uniform')
    first=time.time();thin=int(tag=='check')
    seed=sr.seed(c+'_'+law+'_'+scheme,j,r,857561)
    rng=np.random.default_rng(seed)
    g=Score(c,j-1);h=Score(c,j)
    pilot0=pilot(c,j,r,law,thin)
    print('grid',c,j,r,law,scheme,n,steps,pilot0.dims,pilot0.pmax,time.time()-first,flush=True)
    with np.load(sr.root(c,j-1,r%3)) as z:
        ids=resample(z['w'],n,rng)
        base=compact(z['U'][ids]);ln_base=float(z['logz'])
    dense=96;F,p,A,laws,branch0,e0=reward(g,base,law,dense,True)
    delta=laws[law];weights=norm(delta)
    loglow=logsumexp(delta)-np.log(n)
    fold=resample(weights,n,rng)
    base=base[fold];ids=ids[fold]
    lo=F[fold]
    lowmass=weights@A[:,2]
    fullkey=dict(case=c,j=j,r=r,law=law,n=n,steps=steps,scheme=scheme,seed=seed,base=ln_base,low_pred=loglow,base_eff=1./(weights@weights),
                 base_mass=lowmass,guide_peak=pilot0.pmax,low_corr=e0)
    guide=float(scheme=='guide')
    inner=pilot0.draw(rng,n) if guide else rng.random((n,7))
    U=np.c_[base[:,:11],inner,base[:,11:]]
    ok=np.flatnonzero(np.all((inner>0.)&(inner<1.),axis=1))
    hi=h(U[ok],law,dense)
    sel=np.isfinite(hi);ok=ok[sel]
    assert len(ok)>.045*n,len(ok)
    hi=hi[sel];lo=lo[ok];U=U[ok];ids=ids[ok]
    Q=pilot0.logq(U[:,11:18])
    enter=np.log(len(ok)/n);total=enter;level=0.;s=0;rows=[]
    while level<1.:
        ratio=hi-lo-guide*Q
        top=next_level(ratio,level,.81)
        shift=(top-level)*ratio
        size=fraction(shift)
        delta=logsumexp(shift)-np.log(len(shift));total+=delta
        a=resample(norm(shift),n,rng)
        U=U[a];hi=hi[a];lo=lo[a];Q=Q[a];ids=ids[a]
        ac=evolve(U,lo,hi,Q,g,h,law,pilot0,top,steps,rng,int(rng.integers(0,24)),guide,dense)
        row=dict(**fullkey,idx=s,start=level,end=top,enter=enter,increment=delta,lnBF=total,ess=size,elapsed=time.time()-first,
              **history(ids),**{'accept_'+k:v for k,v in ac.items()})
        rows.append(row);s+=1
        print(s,round(top,6),round(total,5),row['parents'],round(row['families'],1),round(row['elapsed'],1),flush=True)
        assert s<=90
        level=top
    low=g(stripA(U),law,dense)
    F,p,A,laws,branches,e1=reward(h,U,law,dense,True)
    err=np.max(abs(F-hi))
    assert err<1.e-5,err
    # Rerun the integration rule at higher order on all final draws.
    error=np.max(abs(h(U,law,156)-F))
    assert error<.0002,error
    key=name(c,j,r,law,scheme)
    root=out if not thin else out/'check'
    root.mkdir(exist_ok=True,parents=True)
    if not thin:
        M.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(M/(key+'.npz'),U=U,F=F,p=p,A=A,branch=branches,ids=ids,law=law,lnBF=total,low_pred=loglow,
             seed=seed,**laws)
    write(root/('levels_'+key+'.csv'),rows)
    results=[]
    for test,v in laws.items():
        t=v-laws[law];w=norm(t)
        score=logsumexp(t)-np.log(n)
        results.append(dict(**fullkey,test=test,lnBF=total,enter=enter,nstep=s,peak=w.max(),eff=1./(w@w),outside=np.mean(~np.isfinite(low)),err_quad=error,
          err_recalc=err,high_corr=e1,change=score,ln_relative=total+loglow+score,elapsed=time.time()-first,node=w@branches,
          **history(ids),**stats(U,p,A,w)))
    write(root/('path_'+key+'.csv'),results)
    print('done',key,round(total,7),round(loglow,6),round(error,10),e0,e1,time.time()-first,flush=True)
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    tag,law,n,steps,scheme,offset=sys.argv[1:7]
    run(hd.bases[i%2],1+2*(i//2%2),int(offset)+i//4,law,int(n),int(steps),scheme,tag)

