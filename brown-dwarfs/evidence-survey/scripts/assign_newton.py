"""Correct matched-location evidences along the observed arc with IAS15.

The same time integration supplies the field, stellar position, stellar
velocity, companion spectral velocity and conditional RVS zero point.
Pair unshifted and translated proposals, with full mixture weights.
Keep the correction at zero shift as a distinct check, including its
identity integral. All coordinate changes are at fixed log q.
"""
from assign_temper import *
import map_dynamics as md
import trajectory as nb
from archival import gaia_anchor
from map_fit import dense

def score(m,X,mask,window):
    # m.batch includes the correct conditional q and P norms in
    # addition to the ordinary change in wide-orbit prior.
    if window=='zero':
        pin(m,0,0)
        return m.batch(X,'')
    prior=0 if window in fixed_size else (2 if window=='common' else 1)
    pin(m,mask,prior)
    return m.batch(X,'B')
def as_physical(m,X,mask,window,y,M):
    h='' if window=='zero' else ('A' if mask==15 else 'B')
    Y=X.copy();w=np.ones(len(X))
    if h:
        w,pa,pb,L=support(X,M,m.nw,window)
        assert min(w)>0
        if h=='A':Y[:,m.nw+1]+=np.log(L)
    pin(m,0,0)
    k,Q=m.batch(Y,h)
    e=abs(y-k-np.log(w)).max()
    assert e<1.e-5,e
    return h,Y,Q,e

def load_source(m,path,window,mask,origin,r,n,rng):
    if window=='zero':
        with np.load(path) as f:
            w=probability(f['lw']);i=resamp(w,n,rng)
            return f['x'][i],i,0.,0.
    if origin=='fleet':
        tag=f'{TAG}_{window}_{mask}_0_{r}'
        g,=read('fleet_runs_'+tag)
        with np.load(D/'outputs'/'transport'/(tag+'.npz')) as f:
            assert int(f['seed'])==int(g['seed']) and int(f['mask'])==mask
            Y=f['X'];i=rng.choice(len(Y),n,replace=False)
            return Y[i],f['parents'][i],float(f['lnBF']),float(f['vel'])
    assert origin=='nested'
    tag=f'{TAG}_{window}_{r}_{mask}'
    g,=read('locfit_'+tag)
    with np.load(D/'outputs'/'where'/(tag+'.npz')) as f:
        assert int(f['seed'])==int(g['seed'])
        i=resamp(probability(f['lw']),n,rng)
        return f['x'][i],i,float(g['bridge']),np.nan

def net(m,h,x,t,eps):
    d=m.d;T=np.r_[d['ti'],d['tg'],d['tr'],t]
    n=m.ni;i=n+m.ng+m.nh
    R,A,B,C=nb.direct(m,x,h,epoch=T,eps=eps,with_c=True)
    img=np.where(d['bb'][:,None],R[:n,:2],C[:n,:2])
    scan=(A[n:i,:2]*d['H'][:,:2]).sum(1)+x[m.nw-1]*d['pf']
    return np.r_[img.ravel(),scan,A[i:i+m.nr,2]],A[-len(t):,2],B[-len(t):,2]

def integrate(m,h,Y,Q,trial):
    t,extra=fc.info(m.k);n=len(Y)
    cp=fc.sky(m,Y,HOSTS.index(h),t)
    s0,quad=reduced(m.k,n,t,extra,cp,True)
    key=selected(m.k)
    rv=np.zeros((n,m.nr))
    ast=np.zeros((n,len(t)));bst=ast.copy()
    good=np.ones(n,dtype=bool)
    q=m.nw+7*len(h);ks=m.d['keep'].sum()
    delta=np.full((n,3),-np.inf);peak=np.zeros((n,5))
    check=np.zeros(5)
    success=0
    for k,y in enumerate(Y):
        x=y[:q];s=y[q:]
        pred=m.predict(x,h)[0]
        C,_=m.whiten(s[:6+m.nj])
        scale=C[ks:]
        ll=md.likelihood(m,pred,s,scale)
        test=-.5*np.r_[Q[k,14]+Q[k,17],Q[k,15:17]]
        check[0]=max(check[0],abs(ll-test).max())
        try:out,u,v=net(m,h,x,t,1.e-9)
        except (nb.rebound.Escape,nb.rebound.Encounter):
            good[k]=False;continue
        b=md.likelihood(m,out,s,scale);delta[k]=b-ll
        if success<4 or trial and success%12==0:
            # Check time ordering against a separate sky-only forward call.
            other=nb.direct(m,x,h)
            fine,u1,v1=net(m,h,x,t,1.e-11)
            check[1]=max(check[1],abs(b-md.likelihood(m,other,s,scale)).max())
            check[2]=max(check[2],abs(b-md.likelihood(m,fine,s,scale)).max())
            check[3]=max(check[3],abs(v-v1).max(),abs(u-u1).max())
            check[4]=max(check[4],abs(b[0]-dense(m,out,s)))
        success+=1
        rv[k]=out[m.rcol];ast[k]=u;bst[k]=v
        change=out-pred
        img=np.linalg.norm(change[m.icol].reshape(-1,2),axis=1);isB=m.d['bb']
        peak[k]=[max(img[isB]),max(img[~isB]),abs(change[m.acol]).max(),
                 abs(change[m.rcol]).max(),abs(v-cp['b'][k]).max()]
        if k%2048==2047:print('propagated',k+1,n,flush=True)
    assert success and check[0]<1.e-5 and check[4]<1.e-5,check
    s1=np.full(n,-np.inf)
    z,var=gaia_anchor(m,Y[good],h,exact=rv[good])
    original=predict(m,Y[:15],h,m.d['tr'])[1][:,:,2]
    u0,v0=gaia_anchor(m,Y[:15],h,exact=original)
    assert max(abs(u0-cp['g'][:15]))<2.e-6 and max(abs(v0-cp['var'][:15]))<1.e-8
    aux=dict(a=ast[good],b=bst[good],g=z,var=var)
    score,quad2=reduced(m.k,int(good.sum()),t,extra,aux,True)
    s1[good]=score[key]
    e=dict(native=check[0],order=check[1],tolerance=check[2],speed=check[3],fields=check[4],
           quad=max(quad,quad2),escapes=(~good).sum())
    return s0[key],s1,delta,peak,e

def logavg(v):
    return logsumexp(v)-np.log(len(v))
def report(row,name,l,parents):
    a=probability(l);b=np.bincount(parents,weights=a)
    row[name]=logavg(l);row[name+'_ESS']=ess(a);row[name+'_family']=ess(b)
    row[name+'_max']=a.max();row[name+'_peak']=b.max()
    part=logsumexp(l.reshape(-1,12),axis=0)-np.log(len(l)/12.)
    row[name+'_se']=np.std(part,ddof=1)/np.sqrt(12.)
    return a
def run(win,mask,origin,r,N,trial):
    start=time.time();src=r%3
    path,z,m=access(which,src)
    assert key=='archive206' and N%12==0
    seed=int.from_bytes(hashlib.sha256(f'ias4_{TAG}_{win}_{mask}_{origin}_{r}_{N}_{trial}'.encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    X,parent,ln0,lnv=load_source(m,path,win,mask,origin,r,N,rng)
    n=m.nw
    with np.load(path) as f:
        d,before,after=md.translate(m,f['chart'][:n])
    idx=rng.permutation(N);X=X[idx];parent=parent[idx]
    Y=np.tile(X,(2,1))
    Y[N:,:n]+=d
    ell,M=score(m,Y,mask,win)
    assert min(ell[:N])>-1.e90
    v=Y.copy();v[:,:n]-=d
    shifted=score(m,v,mask,win)[0]
    np.testing.assert_allclose(shifted[N:],ell[:N],rtol=1.e-9,atol=2.e-5)
    base=logsumexp(np.stack([ell,shifted]),axis=0)-np.log(2.)
    ok=ell>-1.e90
    assert min(base)>-1.e90
    ratio=np.where(ok,ell-base,-np.inf)
    h,T,Q,err=as_physical(m,Y[ok],mask,win,ell[ok],M[ok])
    s0,s1,diff,norm,checks=integrate(m,h,T,Q,trial)
    wd=np.full(2*N,-np.inf);ws=wd.copy();wk=wd.copy()
    wd[ok]=np.sum(diff,axis=1);ws[ok]=wd[ok]+s1;wk[ok]=s0
    entry=dict(key=key,case=which,window=win,rep=r,source=src,origin=origin,host=h or '0',
        n=N,trial=trial,seed=seed,lnBF=ln0,ln_vel=lnv,prior=err,initial=before,proposed=after,
        invalid=(~ok).sum(),**checks)
    family=np.tile(parent,2)
    for label,v in [('zero',np.zeros(N)),('pair',ratio)]:
        n0=len(v)
        report(entry,'kin_'+label,v,family[:n0])
        report(entry,'kspec_'+label,v+wk[:n0],family[:n0])
        report(entry,'arc_'+label,v+wd[:n0],family[:n0])
        a=report(entry,'spec_'+label,v+ws[:n0],family[:n0])
        if label=='pair':
            g=np.isfinite(ws[ok])
            for label0,col in zip(['B_mas','c_mas','AL_mas','rv_mps','companion_mps','dimage','dabs','drv','dspec'],
                              [*norm.T,*diff.T,s1-s0]):
                for p,w in zip(['05','50','95'],quant(col[g],a[ok][g],[.05,.5,.95])):entry[label0+p]=w
    entry.update(seconds=time.time()-start)
    tag=f'{TAG}_{win}_{h or "0"}_{origin}_{r}'
    root=D/'outputs'/'arc'
    if not trial:
        root.mkdir(exist_ok=True,parents=True)
        sample.save(root/(tag+'.npz'),X=X,offset=d,parent=parent,ratio=ratio,wd=wd,ws=ws,wk=wk,ok=ok,delta=diff,norm=norm)
    write(('arctest_' if trial else 'arcfit_')+tag,[entry])
    print('done',tag,entry['arc_pair'],entry['arc_zero'],entry['kin_pair'],entry['spec_pair_family'],checks,entry['seconds'],flush=True)
if __name__=='__main__':
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    origin=sys.argv[3];windows0=sys.argv[4].split(',');N=int(sys.argv[5]);start=int(sys.argv[6])
    choices=[(w,u)for w in windows0 for u in ([0,15] if w!='zero' else [0])]
    r,z=divmod(ix,len(choices))
    run(*choices[z],origin,start+r,N,int(task=='atest'))
