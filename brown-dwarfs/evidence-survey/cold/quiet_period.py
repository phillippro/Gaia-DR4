"""Test a near-quarter-year signal on stars independent of J1316.

For each held-out field star compare Gaia along-scan centroids with
centres from the detector windows. Retain an independent intercept for
each CCD strip and row in the latter. Fit parallax, colour term, two
positions and two proper motions each time. A common vector seen across
the field is a control for calibration, never a third observation.
"""
from psf_pair import *
from arc_search import harmonic, precision, G
from scipy.spatial import cKDTree
from types import SimpleNamespace

def catalog():
    return {(t['field'],int(t['order'])):t for t in rd(WIN/'quiet_stars.csv')}
def join(code,j):
    file=WIN/f'astro_quiet_{code}_{j//4:02d}.npz'
    u=load('epQuiet',code,'field',j%4)
    ix=np.where(u.group==j)[0]
    with np.load(file)as h:
        where={(int(t),int(k)):i for i,(t,k)in enumerate(zip(h['tid'],h['ccd']))}
        m=np.array([where[int(u.ids[i]),int(u.Z[i,3])]for i in ix])
        x=h['X'][m]
    Z=u.Z[ix];tid=u.ids[ix]
    assert np.isfinite(x[:,:4]).all()
    # First-order inverse precision from the centroid derivative
    # after removing the local level, slope and intensity scale.
    info=(u.H[ix]**2).sum(1)*u.flux[ix]**2
    dy=Z[:,7]/np.sqrt(np.maximum(info,1.e-8))
    dy*=np.maximum(1.,u.std[ix])
    im=Z[:,6]+Z[:,7]*u.loc[ix]
    ctr=Z[:,6]+.5*Z[:,7]*(u.m-1.)
    finite=np.isfinite(im+dy)
    unique,gi=np.unique(tid,return_inverse=True)
    lo=np.full(len(unique),np.inf);hi=-lo
    np.minimum.at(lo,gi,ctr);np.maximum.at(hi,gi,ctr)
    geom=(hi-lo<=600.)[gi]
    m=geom&finite&u.ok[ix]&(dy<100.)
    gaia=(x[:,6]==1.)&np.isfinite(x[:,4]+x[:,5])&(x[:,5]>0.)
    return SimpleNamespace(Z=Z,x=x,tid=tid,m=m,gaia=gaia,im=im,dy=dy)
def columns(z,time,U,pf,cf,level):
    a=np.c_[U,U*(time/Y)[:,None],pf,cf]
    if level=='standard':return a
    A=np.c_[a,np.ones(len(z)),z[:,1]-1.5]
    if level=='basic':return A
    for key in (3,2):
        for k in np.unique(z[:,key])[1:]:A=np.c_[A,(z[:,key]==k).astype(float)]
    return A

def build(d,mode):
    ix=(d.gaia if mode=='gaia'else d.m).copy()
    if mode in ('matched','matchGaia','difference'):ix=d.gaia&d.m
    if mode=='difference':
        raw=d.im-d.x[:,4];err=np.hypot(d.dy,d.x[:,5])
    elif mode in ('gaia','matchGaia'):raw,err=d.x[:,4],d.x[:,5]
    else:raw,err=d.im,d.dy
    _,ii=np.unique(d.tid,return_inverse=True)
    ix&=(np.bincount(ii,weights=ix.astype(float))[ii]>=3)
    if sum(ix)<80:return None
    tid,i=np.unique(d.tid[ix],return_inverse=True)
    n=len(tid)
    if n<22:return None
    z=d.Z[ix];x=d.x[ix];time=x[:,0]-7.5*Y
    U=unit(x[:,1])
    level='standard'if mode in ('gaia','matchGaia')else 'cell'
    A=columns(z,time,U,x[:,2],x[:,3],level)
    y=raw[ix];s=np.hypot(err[ix],.07)
    first=np.r_[0,np.flatnonzero(np.diff(i))+1]
    assert np.all(np.diff(i)>=0)
    def avg(a):return np.add.reduceat(a,first)/np.bincount(i)
    def total(a):return np.add.reduceat(a,first,axis=0)
    # 0.2 mas visit floor as in the screening fit. Reduce the leverage
    # of unusually poor visits, using weights fitted under the null only.
    j=.2;w=s**-2;V=np.ones(n)
    p=np.linalg.lstsq(A/s[:,None],y/s,rcond=1.e-10)[0]
    X=np.c_[y-A@p,A,np.ones(len(A))]
    Q=total(X.transpose(0,1)[:,:,None]*X[:,None,:]*w[:,None,None])
    for it in range(12):
        den=Q[:,-1,-1]
        B=Q-Q[:,:,-1,None]*Q[:,None,-1,:]/(j**-2+den)[:,None,None]
        H=B*V[:,None,None]
        inv,rank=precision(H[:,1:-1,1:-1].sum(0))
        t=inv@H[:,1:-1,0].sum(0)
        res=X[:,0]-A@t
        shift=total(w*res)/den
        sig=np.sqrt(1./den+j*j)
        r=shift/sig
        a=max(1.,1.4826*np.median(abs(r-np.median(r))))
        V=1./(1.+(r/(3.8*a))**2)
    v=H[:,-1,1:-1]
    g=H[:,-1,0]-v@t
    K=np.diag(H[:,-1,-1])-v@inv@v.T
    J=H[:,1:-1,0]-H[:,1:-1,1:-1]@t
    assert max(abs(J.sum(0)))<1.e-5
    avgU=np.column_stack([avg(c)for c in U.T])
    return SimpleNamespace(n=n,nccd=sum(ix),tid=tid,j=j,v=v,inv=inv,J=J,K=(K+K.T)*.5,g=g,rank=rank,dim=A.shape[1],
              par=p+t,t=avg(time),U=avgU,s=sig,r=shift,wt=V,scale=a,
              med=np.median(abs(shift)),angle=np.rad2deg(np.arctan2(*avgU.T)))
def summarize(d,lab,dest,reps=511):
    k=d.K
    freq=1./np.array([90.27,90.88918,91.3125,89.6637,62.64,117.35,19.357])
    Z=harmonic(d.t,d.U,freq)
    H=(Z.transpose(0,2,1)@k)@Z
    rhs=-Z.transpose(0,2,1)@d.g
    cov=np.linalg.inv(H)
    x=(cov@rhs[:,:,None])[:,:,0]
    power=np.sum(x*rhs,1)
    cuts=np.unique(np.floor(d.t/3.),return_inverse=True)[1]
    seed=zlib.crc32(f"{lab['code']}_{lab['star']}".encode())
    flip=np.random.default_rng(seed).choice([-1.,1.],size=(cuts.max()+1,reps))[cuts]
    noise=-d.g[:,None]*flip+d.v@d.inv@(d.J.T@flip)
    C=Z.transpose(0,2,1)@noise
    null=np.sum(C*(cov@C),1)
    s=np.linalg.svd(x.reshape(-1,2,2),compute_uv=False)
    q=dict(**lab,n=d.n,nccd=d.nccd,n3=len(set(cuts)),rank=d.rank,dim=d.dim,
          parallax=d.par[4],color=d.par[5],pmE=d.par[2],pmN=d.par[3],
          med=d.med,robust=d.scale,down=np.sum(d.wt<.5),typical=np.median(d.s),seed=seed,reps=reps)
    res=[]
    for i,f in enumerate(freq):
        rec=dict(**q,period=1./f,axis=s[i,0],minor=s[i,1],power=power[i],null50=np.median(null[i]),
           null95=np.quantile(null[i],.95),tail=(1+sum(null[i]>=power[i]))/(1+reps))
        for j in range(4):
            rec['x'+str(j)]=x[i,j]
            rec['b'+str(j)]=rhs[i,j]
            for a in range(4):rec[f'H{j}_{a}']=H[i,j,a]
        res.append(rec)
    visits=[]
    for i in range(d.n):visits.append(dict(**lab,tid=d.tid[i],t=d.t[i],angle=d.angle[i],res=d.r[i],sigma=d.s[i],wt=d.wt[i],g=d.g[i]))
    return res,visits
def run(tag,code,j):
    meta=catalog()[code,j]
    path=WIN/tag;path.mkdir(exist_ok=True)
    d=join(code,j);r=[];v=[]
    for m in ('gaia','image','matched','matchGaia','difference'):
        e=build(d,m)
        if e is None:continue
        a,b=summarize(e,dict(code=code,star=j,source_id=meta['source_id'],mode=m),path)
        r.extend(a);v.extend(b)
        z=a[0];print(code,j,m,z['n'],z['parallax'],z['power'],z['tail'],flush=True)
    if r:
        save(path/f'field_{code}_{j}.csv',r)
        save(path/f'visits_{code}_{j}.csv',v)
if __name__=='__main__':
    tag,codes=sys.argv[1:3]
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    steps=int(sys.argv[3]) if len(sys.argv)>3 else 1
    for code,j in list(product(codes.split(','),range(32)))[idx*steps:(idx+1)*steps]:run(tag,code,j)
