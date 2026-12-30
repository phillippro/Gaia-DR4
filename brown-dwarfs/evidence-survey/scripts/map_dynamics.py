"""Change the full sky-field fits to interacting trajectories at actual epochs.

Use a balanced mixture of translations of the original Kepler posterior.
The translations touch only the physical Cartesian wide state, preserving
volume, the inner priors, and all noise and field registration coordinates.
Recompute the outer prior, Hill prior and *all* image maps at each draw.
An independent identity integral targets the original Kepler model.
"""
from velocity_alias import *
import trajectory as nb
from condition import reference_noise
import time,hashlib

def likelihood(m,y,s,projector):
    y=np.ascontiguousarray(y,dtype=float)
    i=lib.field_image(m.ptr,addr(y),addr(s))
    p=projector@(y-m.y)
    a=p[:m.ng+m.nh]
    v=p[m.ng+m.nh:]
    return np.array([i,-.5*(a@a),-.5*(v@v)])
def translate(m,x):
    if not m.known:return np.zeros_like(x),0.,0.
    # Only for proposing. Use the deterministic center that served in
    # the original chart. The targets contain no proxy ellipses.
    W,_=m.whiten(reference_noise(m));k=m.nw-4
    def weight(v,b):return np.r_[W@v,b/m.d['sma']]
    base=m.predict(x)[0]
    s=1.e-6*np.maximum(abs(x),1.)
    J=np.column_stack([weight(m.predict(x+a)[0]-m.predict(x-a)[0],2.*a[k])/(2.*h)
                      for a,h in zip(np.diag(s),s)])
    first=weight(nb.direct(m,x,'')-base,0.)
    change=-np.linalg.lstsq(J,first,rcond=None)[0]
    end=weight(nb.direct(m,x+change,'')-base,change[k])
    return change,np.linalg.norm(first),np.linalg.norm(end)
def run(token,tag,r,j,N,trial=0):
    key,case=token.split('.')
    m,g=loadmodel(key,case,r)
    rngseed=int.from_bytes(hashlib.sha256(repr(('field_ias',key,case,tag,r,j,trial)).encode()).digest()[:4],'big')
    rng=np.random.default_rng(rngseed);t0=time.time()
    X,M,W,a=reference(m,g,r,j);h=HOSTS[j];n=m.nw;q=n+len(h)*7
    file,_=list(list_results(m.k,j,[g]))[r]
    with np.load(file) as f:
        shift,old,new=translate(m,f['chart'][:n])
    weights=np.array([.35,.50,.15]) if m.known else np.ones(1)
    table=np.array([0.,1.,1.75])[:len(weights),None]*shift
    ii=resamp(W,N,rng);comp=rng.choice(len(weights),size=N,p=weights)
    Y=X[ii].copy();Y[:,:n]+=table[comp]
    # Evaluate normalized mixture density on overlapping posterior copies.
    # All components have the same normalizing constant and Jacobian.
    terms=[]
    for u,w in zip(table,weights):
        V=Y.copy();V[:,:n]-=u
        l,meta=m.batch(V,h)
        if not terms:L,H=l,meta
        terms.append(np.where(l>-1.e90,l+np.log(w),-np.inf))
    mix=logsumexp(terms,axis=0)
    np.testing.assert_allclose(np.array(terms)[comp,np.arange(N)]-np.log(weights[comp]),
                  M[ii,21],rtol=1.e-9,atol=1.e-6)
    assert np.isfinite(mix).all()
    orig=np.where(L>-1.e90,L-mix,-np.inf)
    result=orig.copy();bad=np.zeros(N,int);bad[~np.isfinite(orig)]=1
    diff=np.full((N,3),np.nan);norm=np.full((N,4),np.nan);dev=np.zeros(N)
    err0=err1=0.;epscheck=0
    print('begin',token,tag,r,h,N,rngseed,old,new,'time',time.time()-t0,flush=True)
    for k in np.flatnonzero(bad==0):
        x=Y[k,:q];s=Y[k,q:]
        u=m.predict(x,h)[0]
        # Reference covariance here is used only for scan/RV rows.
        # Their linear nuisance spaces are disjoint. No system uses
        # correlated terms between these blocks and the image maps.
        C,_=m.whiten(s[:6+m.nj])
        A=C[m.d['keep'].sum():]
        assert len(A)==m.ng+m.nh+m.nr
        ll=likelihood(m,u,s,A)
        chk=-.5*np.r_[H[k,14]+H[k,17],H[k,15:17]]
        dev[k]=abs(ll-chk).max()
        assert dev[k]<1.e-5,(k,ll,chk)
        try:
            y=nb.direct(m,x,h)
        except (nb.rebound.Encounter,nb.rebound.Escape):
            bad[k]=2;result[k]=-np.inf
            continue
        d=likelihood(m,y,s,A)-ll
        assert np.isfinite(d).all()
        if epscheck<3:
            # Independent dense image interpolation, plus a re-integration
            # at a hundredfold finer local IAS15 error tolerance.
            refined=nb.direct(m,x,h,eps=1.e-11)
            v=likelihood(m,refined,s,A)-ll
            err0=max(err0,abs(sum(d-v)));err1=max(err1,abs(dense(m,y,s)-ll[0]-d[0]))
            epscheck+=1
        delta=y-u
        bimg=m.d['bb'];z=delta[m.icol].reshape(-1,2)
        norm[k]=[np.linalg.norm(z[bimg],axis=1).max(initial=0.),
                 np.linalg.norm(z[~bimg],axis=1).max(initial=0.),
                 max(abs(delta[m.acol])),max(abs(delta[m.rcol]))]
        result[k]+=sum(d);diff[k]=d
        if k and k%2048==0:print('processed',k,time.time()-t0,flush=True)
    assert epscheck==3 and err1<.00001,(epscheck,err0,err1)
    assert np.any(np.isfinite(result))
    z=logsumexp(result)-np.log(N)
    split=logsumexp(result.reshape(16,-1),axis=1)-np.log(N/16.)
    p=probability(result);par=np.bincount(ii,weights=p)
    identity=np.exp(logsumexp(orig)-np.log(N))
    ok=bad==0
    out=dict(key=key,case=case,hd=m.k,rep=r,host=h or '0',model=j,tag=tag,n=N,seed=rngseed,trial=trial,orig_seed=a['seed'],
        delta=z,identity=identity,ess=ess(p),peak=p.max(),parent_eff=ess(par),parent_peak=par.max(),
        valid=ok.sum(),outside=(bad==1).sum(),encounter=(bad==2).sum(),first=old,after=new,
        lower=min(split),upper=max(split),se=split.std(ddof=1)/4.,eps=err0,interp=err1,original=dev.max(),
        version=nb.rebound.__version__,seconds=time.time()-t0)
    for label,values in zip('change_B_mas change_c_mas scan_mas RV_mps delta_image delta_astr delta_rv'.split(),
                            list(norm.T)+list(diff.T)):
        for nm,v in zip(['05','50','95'],quant(values[ok],p[ok],[.05,.5,.95])):out[label+nm]=v
    if 'B' in h:
        i=h.index('B')
        o=orbit_values(Y[ok],H[ok],h,n,i)
        for name in ['p','m','e','alpha']:
            for nm,v in zip(['05','50','95'],quant(o[name],p[ok],[.05,.5,.95])):out['B_'+name+nm]=v
        out.update(focus=p[ok]@((o['p']>=470.)&(o['p']<=540.)),near277=p[ok]@(abs(o['p']/277.59-1.)<.05))
    prefix='_'.join([key,case,tag,str(r),str(j),str(trial)])
    folder=O/'interacting_fields';folder.mkdir(exist_ok=True)
    np.savez_compressed(folder/(prefix+'.npz'),parent=ii,seed=rngseed,choice=comp,offset=table,lw=result,
                control=orig,bad=bad,observable=norm,change=diff)
    write('idyn_'+prefix,[out])
    print('summary',z,identity,ess(par),par.max(),err0,err1,dev.max(),out['seconds'],flush=True)
if __name__=='__main__':
    _,tokens,settings,tag,n,trial=sys.argv
    a=tokens.split(',');b=list(map(int,settings.split(',')))
    v,i=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(a))
    r,j=divmod(v,len(b))
    run(a[i],tag,r,b[j],int(n),int(trial))
