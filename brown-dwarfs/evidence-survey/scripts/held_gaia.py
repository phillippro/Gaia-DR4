"""A blind search of the withheld absolute Gaia motion of A.

Simulate the same Gaia timing, projections, parallax factors and block
noise. Project away the same nuisance columns from every simulation and
from the data. Estimate a center/metric from one fit of the external
observations and calibrate on separate realizations of the other fits.
"""
from forecast_astrometry import *
import map_fit as mf
import hashlib,time
from scipy.linalg import solve_triangular
from scipy.special import ndtr
from scipy.stats import beta
def load_catalogue(k):
    name='pztel' if k=='174429' else k
    target,=[r for r in rc.read('provenance/reductions.csv') if r['hd']==name]
    sid=target['source_id']
    a,=[r for r in rc.read(rc.C/'dr4all.csv') if r['source_id']==sid]
    o=[r for r in rc.read(rc.C/'dr4orb.csv') if r['source_id']==sid]
    rows=rc.read(rc.G/(name+'_qc.csv'))
    t,s,c,pf,col,sig,y,_,_=rc.from_qc(name,a)
    off=rc.orbit(o[0],t,s,c)[0] if o else None
    mjd=t*rc.YR+rc.T0
    visit=[v['transit_id'] for v in rows]
    group=np.cumsum(np.r_[True,np.diff(mjd)>4.])
    return dict(sid=sid,mjd=mjd,s=s,c=c,pf=pf,y=y,sig=sig,t=t,col=col,alt=off,visit=visit,group=group)
def pull(k,j,r,origin,n,rng):
    h=HOSTS[j]
    no=origin=='external'
    if k in more:
        where0=[where(k)] if no else base_folder(k)
        model0=Trial(k,'onlyHip' if no else 'raw')
    else:
        token=full[IDs.index(k)]
        key,which=token.split('.')
        label='onlyHip' if no else 'raw'
        where0=[token_name(token,label)] if no else [mf.folder(key,which)]
        model0=model(token,label,r)
    path,z=list(list_results(k,j,where0))[r]
    with np.load(path) as f:
        w=probability(f['lw']);idx=resamp(w,n,rng)
        X=f['x'][idx]
        truth=f['meta'][idx]
    if no:
        lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
        lib.set_hill(model0.ptr,.40 if j else 0.)
        v=model0.batch(X[:32],h)[1]
        np.testing.assert_allclose(v[:,21],truth[:32,21],rtol=1.e-9,atol=2.e-5)
        assert model0.length==0 and model0.khip
    return model0,X,z['seed'],len(set(idx))
def curves(k,j,r,catalogue,n,origin,rng):
    model0,X,seed,distinct=pull(k,j,r,origin,n,rng)
    m=model0;h=HOSTS[j];n=m.nw
    t,s,c=[catalogue[f] for f in ('mjd','s','c')]
    def scan(x):return x[...,0]*s+x[...,1]*c
    values=[]
    for i in range(0,len(X),256):
        a=X[i:i+256];w=a[:,:n]
        R,A,B=predict(m,a,h,t)
        _,A0,B0=predict(m,w,'',t)
        ao=scan(A);aw=scan(A0);bx=scan(B0)
        _,_,ma,mb,mc,plx=unp(w)
        wide=-(mb/(ma*MJ+mc))[:,None]*bx
        known=aw-wide
        if not m.known:assert np.max(abs(known))<1.e-8
        if 'A' not in h:assert np.max(abs(ao-aw))<1.e-8
        values.append(dict(signal=ao,wide=wide,c=known,extra=ao-aw,pi=plx,mass=mb))
    u={field:np.concatenate([v[field] for v in values])for field in values[0]}
    return u,seed,distinct
def weights(d,J,free=True):
    H=rc.design(d['t'],d['s'],d['c'],d['pf'],d['col'])
    if not free:H=H[:,[0,1,3,4,5]]
    g=d['group'];D=np.diag(d['sig']**2+.035**2)+J**2*(g[:,None]==g)
    L=np.linalg.cholesky(D)
    W=solve_triangular(L,np.eye(len(L)),lower=True)
    A=W@H
    Q,R=np.linalg.qr(A,mode='complete')
    n=H.shape[1];assert np.linalg.matrix_rank(A)==n
    mat=Q[:,n:].T@W
    view=np.eye(len(L))-H@np.linalg.solve(R[:n],Q[:,:n].T@W)
    assert max(abs(mat@H).max(),abs(view@H).max())<1.e-7
    np.testing.assert_allclose(mat@D@mat.T,np.eye(len(mat)),atol=1.e-8)
    np.testing.assert_allclose(mat@view,mat,atol=1.e-8)
    return mat,view,D
def exact_metric(a,b):
    return np.einsum('ij,ij->i',a,b)
def power(Y,T):
    return np.sum((Y@T)**2,axis=1)
def scan_grid(d,proj,sparse=False):
    t=d['mjd']-rc.T0
    f=np.linspace(.001,.1,1+(98 if sparse else int(np.ceil(.099*np.ptp(t)*5))))
    p=np.array([100.,169.45,277.59,365.25,470.,500.,540.])
    f=np.unique(np.r_[f,1./p])
    M=2.*np.pi*f[:,None]*t
    u=np.sin(M);v=np.cos(M)
    H=np.stack([d['s']*u,d['c']*u,d['s']*v,d['c']*v],axis=-1)
    raw=proj@H
    B,R=np.linalg.qr(raw)
    assert abs(np.diagonal(R,axis1=1,axis2=2)).min()>1.e-8
    return 1./f,B,raw
def scan(Y,T):
    m,n,h=T.shape
    out=np.zeros((len(Y),m),np.float32)
    for j in range(0,m,150):
        A=np.ascontiguousarray(T[j:j+150].transpose(1,0,2).reshape(n,-1),dtype=np.float32)
        V=(Y.astype(np.float32)@A).reshape(len(Y),-1,h)
        out[:,j:j+150]=np.einsum('ijk,ijk->ij',V,V)
    return out
def tail(row,key,observed,cal):
    bad=int((cal>=observed).sum());N=len(cal)
    row[key]=observed;row[key+'_tail']=(1.+bad)/(1.+N)
    row[key+'_low']=beta.ppf(.025,bad,N-bad+1) if bad else 0.
    row[key+'_high']=beta.ppf(.975,bad+1,N-bad) if bad<N else 1.
    row[key+'_cut']=np.quantile(cal,.99)
def probe(d,train,hold,J,free,seed,label,small=False):
    # Reference errors have two fixed components. This comparison
    # projects out the absolute frame again, without tying to Hipparcos.
    mat,V,C=weights(d,J,free)
    def sig(u):return u['signal']+(0 if free else u['pi'][:,None]*d['pf'])
    A=sig(train);B=sig(hold)
    m=A.mean(0)
    T=(A-m)@mat.T
    C0=T.T@T/(len(T)-1)+np.eye(len(mat))
    L=np.linalg.cholesky(C0)
    W=solve_triangular(L,np.eye(len(L)),lower=True)
    Z=W@mat
    rng=np.random.default_rng(seed)
    # The Gaussian draws are common within a repeat across noise
    # sensitivities. Generate in the observation basis to test V and mat.
    noise=rng.normal(size=B.shape)@np.linalg.cholesky(C).T
    Y=np.vstack([d['y']-m,B-m+noise])@Z.T
    S=exact_metric(Y,Y)
    h=dict(**label,prior_mas=J,parallax='free' if free else 'forecast',nrows=len(m),rank=len(mat),trials=len(B),seed=seed,
           training=len(A),ndyn=np.trace(C0-np.eye(len(mat))),chi0=np.linalg.norm(mat@d['y'])**2 if free else '',
           null_norm=np.linalg.norm(mat@(d['y']-m))**2,mean_sim=np.mean(S[1:]),eff=np.linalg.cond(C0))
    tail(h,'chi',S[0],S[1:])
    P,bank,R=scan_grid(d,Z,small)
    F=scan(Y,bank)
    precise=np.sum((Y[0]@bank)**2,axis=1)
    err=abs(precise-F[0]).max()
    assert err<1.e-3
    idx=int(np.argmax(precise))
    T0a=R[idx]
    co=np.linalg.lstsq(T0a,Y[0],rcond=None)[0]
    assert abs(precise[idx]-(S[0]-np.linalg.norm(Y[0]-T0a@co)**2))<1.e-7
    h.update(grid=len(P),best_P=P[idx],best_alpha=np.linalg.svd(co.reshape(2,2),compute_uv=False)[0],error=err)
    tail(h,'peak',precise[idx],F[1:].max(1))
    for key,p in [('fixed',277.59),('annual',365.25),('p500',500.)]:
        i=np.argmin(abs(P-p));assert abs(P[i]-p)<1.e-8
        tail(h,key,precise[i],F[1:,i])
    win=(P>=470.-1.e-9)&(P<=540.+1.e-9)
    tail(h,'long',max(precise[win]),F[1:,win].max(1))
    curve=[];m0=d['y']@V.T
    pred=A@V.T
    z=pred.mean(0);off=d['alt']
    if free:
        aW=train['wide']@V.T;aC=train['c']@V.T
        h.update(wide_rms=np.sqrt(np.mean(aW.mean(0)**2)),c_rms=np.sqrt(np.mean(aC.mean(0)**2)),
             total_rms=np.sqrt(np.mean(z**2)),obs_rms=np.sqrt(np.mean(m0**2)),residual_rms=np.sqrt(np.mean((m0-z)**2)))
        if off is not None:
            lv=V@off
            h.update(orb_chi=np.linalg.norm(mat@(d['y']-off))**2,orb_diff=np.sqrt(np.mean((lv-z)**2)),
                     orb_inter=np.dot(lv,z)/np.linalg.norm(lv)/np.linalg.norm(z))
        if J==.03:
            error0=np.sqrt(np.diag(V@C@V.T))
            zc=(B+noise)@V.T
            q=np.quantile(zc,[.025,.16,.84,.975],axis=0)
            for i in range(len(m0)):
                curve.append(dict(**label,transit=d['visit'][i],time=d['mjd'][i],s=d['s'][i],c=d['c'][i],data=m0[i],
                   err=error0[i],mean=z[i],extra=z[i]-aW[:,i].mean()-aC[:,i].mean(),
                   wide=aW[:,i].mean(),known_c=aC[:,i].mean(),model_sd=np.std(pred[:,i],ddof=1),
                   q025=q[0,i],q16=q[1,i],q84=q[2,i],q975=q[3,i],
                   orbit_cat=lv[i] if off is not None else '',resid=m0[i]-z[i]))
    return h,curve
def run(k,j,r,small=False,origin='external'):
    start=time.time()
    d=load_catalogue(k)
    seed=int.from_bytes(hashlib.sha256(f'curv31_{k}_{r}'.encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    N=192 if small else 4096
    draws=[];seeds=[];counts=[]
    for g in [r,(r+1)%3,(r+2)%3]:
        x,sd,ct=curves(k,j,g,d,N,origin,rng)
        draws.append(x);seeds.append(sd);counts.append(ct)
    assert len(set(seeds))==3
    train=draws[0];hold={f:np.vstack([v[f] for v in draws[1:]])if train[f].ndim>1 else np.r_[draws[1][f],draws[2][f]]for f in train}
    label=dict(hd=k,source_id=d['sid'],model=j,rep=r,origin=origin)
    out=[]
    for J in (.03,.08):
        for free in (True,False):
            a,b=probe(d,train,hold,J,free,seed,label,small)
            a.update(fit=seeds[0],fit1=seeds[1],fit2=seeds[2],n_min=min(counts),plx50=np.median(train['pi']),
                plx05=np.quantile(train['pi'],.05),plx95=np.quantile(train['pi'],.95),
                mass50=np.median(train['mass']),seconds=time.time()-start)
            out.append(a)
            if b:curve=b
            print(k,j,r,origin,J,free,a['chi_tail'],a['peak_tail'],a['best_P'],time.time()-start,flush=True)
    base=('holdtest' if small else 'holdGaia')+f'_{k}_{j}_{r}_{origin}'
    write(base+'_scores',out);write(base+'_curve',curve)
if __name__=='__main__':
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    task=sys.argv[1]
    keys=sys.argv[2].split(',')
    args=[(k,int(j))for k in keys for j in sys.argv[3].split(',')]
    r,i=divmod(ix,len(args))
    run(*args[i],r,task=='test',sys.argv[4])
