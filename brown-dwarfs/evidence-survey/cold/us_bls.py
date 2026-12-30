"""Period, phase and duration search for dips on USco 1610 B.

No Gaussian false-alarm conversion. Compare the maximum after searching
the entire bank with maxima from the same search on block randomized
residuals. Retain the original irregular times and detector weights.
"""
from us_dip import *
from scipy.sparse import csr_matrix
import ctypes as cc,time
BL=K/'boxes'
DIST=TEMP/'batches'
ND=np.ctypeslib.ndpointer(dtype=np.float64,flags=('C_CONTIGUOUS',))
NI=np.ctypeslib.ndpointer(dtype=np.int32,flags=('C_CONTIGUOUS',))
def search(t,y,w,keep=1,sample=1):
    v=np.asarray(y)
    if v.ndim==1:v=v[:,None]
    n,m=v.shape
    assert np.isfinite(v).all()
    lib=cc.CDLL(str(P/'us_boxes.so'));fn=lib.uk_boxes;i=cc.c_int
    fn.argtypes=[i,i,ND,ND,ND,i,ND,NI,NI,i,i,ND];fn.restype=i
    # The shortest boxes span 0.0375 P^(1/3) day. Max drift
    # between two frequencies over the campaign is 0.013 P^(1/3).
    fmin=1./15.;fmax=1./.45
    width=(fmax**(1./3.)-fmin**(1./3.))
    f=np.linspace(fmin**(1./3.),fmax**(1./3.),int(np.ceil(3.*width*np.ptp(t)/.013*sample))+1)**3
    b=np.rint(80.*sample*f**(-2./3.)).astype(np.int32)
    d=(np.array([3,4,6,8])*sample).astype(np.int32)
    out=np.zeros((keep,m,5))
    n0=time.perf_counter()
    def a(z):return np.ascontiguousarray(z,dtype=np.float64)
    status=fn(n,m,a(t-t.min()),a(w),a(v),len(f),a(f),b,d,len(d),keep,out)
    cost=time.perf_counter()-n0
    assert status==0,status
    return out,f,b,cost
def timing(t,f,b,r,h):
    i=int(r[1]);j=int(r[2]);l=int(r[3]);p=1./f[i]
    epoch=t.min()+(j+.5*l)*p/b[i]
    dt=p*l/b[i]
    x=(t-epoch)/p;cycle=np.rint(x).astype(int)
    phase=(t-t.min())*f[i];nb=(b[i]*(phase-np.floor(phase))).astype(int)
    inside=(nb-j)%b[i]<l
    assert np.all((abs(abs(x-cycle)-.5*l/b[i])<1.e-8)|(inside==(abs(x-cycle)<.5*l/b[i])))
    return p,epoch,dt,cycle,inside
def stats_event(t,f,b,r,y,w):
    p,t0,d,z,u=timing(t,f,b,r,None)
    N=w.sum();N0=w[u].sum()
    ds=w@(y)/N-w[u]@y[u]/N0;depth=ds/(1.-N0/N)
    score=depth*np.sqrt(N0*(1.-N0/N))
    assert abs(score-r[0])<1.e-6 and abs(depth-r[4])<1.e-6,(score,r)
    y0=w[~u]@y[~u]/w[~u].sum()
    a=np.unique(z[u]);M=np.array([w[u&(z==k)].sum()for k in a])
    S=np.array([w[g]@(y0-y[g])for k in a if (g:=u&(z==k)).any()])
    odd=np.abs(a)%2==1
    power=(np.sum(S)-np.max(S))/np.sqrt(max(1.e-5,M.sum()-M[np.argmax(S)]))
    return dict(P=p,epoch=t0,duration=d,npts=int(u.sum()),ntrans=len(a),nloss=int((S>0.).sum()),score=score,
        support=M.sum(),depth=depth,dom=np.max(S)/sum(S),drop=power,even=sum(S[~odd])/max(sum(M[~odd]),.01),
        odd=sum(S[odd])/max(sum(M[odd]),.01),error=abs(score-r[0]))
def best(t,y,w,sub=1):
    # One peak per interval before suppressing closely adjacent maxima.
    R,f,b,cpu=search(t,y,w,256,sub)
    g=R[:,0];h=[]
    for r in g[np.argsort(-g[:,0])]:
        if r[0]<=0.:continue
        if any(abs(1./u['P']-f[int(r[1])])<.5/np.ptp(t)for u in h):continue
        a=stats_event(t,f,b,r,y,w)
        a.update(rank=len(h)+1,cpu=cpu,bank=len(f))
        h.append(a)
        if len(h)==20:break
    return h
def rolling(t,width=.33):
    dt=t[:,None]-t[None,:];w=np.where((abs(dt)<width*2.7)&(abs(dt)>.10),np.exp(-.5*(dt/width)**2),0.)
    assert min(w.sum(1))>0.
    return csr_matrix(w/w.sum(1)[:,None])
def clean(y,W,scale):
    # A clipped local smoother, omitting the central five hours.
    y=np.asarray(y)
    return y-W@np.clip(y,-4.*scale,4.*scale)
def reference(t,y,sd,opt='main'):
    W=rolling(t,.6 if opt=='long'else .33)
    x=clean(y-med(y),W,mad(y));m=mad(x)
    # Estimate a slowly changing scale. No phase-dependent exclusions.
    group=np.floor((t-t.min())/2.).astype(int)
    s=np.array([mad(x[abs(group-i)<=1])for i in range(group.max()+1)])[group]
    u=np.clip(sd/med(sd),.65,2.5)
    h=np.hypot(.7*m,s*.71)*np.sqrt(u)
    w=(m/np.clip(h,.6*m,2.*m))**2
    if opt=='flat':w[:]=1.
    w/=np.mean(w)
    return W,x,m,h,w
def finalize(x,m,n=9.):
    return np.clip(x,-n*m,n*m)
def contiguous(t):
    # A few isolated cadences have no time-local estimate after masking
    # the exposure and its neighbours. Exclude them in all branches.
    use=np.ones(len(t),bool)
    while True:
        dt=abs(t[:,None]-t[None,use])
        test=use&(((dt>.10)&(dt<.88)).sum(1)>=8)
        if np.array_equal(test,use):return use
        use=test
def get(mode,channel):
    with np.load(TEMP/f'curve_{mode}.npz')as q:
        k=q['q'];t=q['t'][k];z=q[channel][k]
        err=q[channel+'err'][k]if channel+'err'in q.files else np.full(len(t),1.)
    ix=contiguous(t)
    return t[ix],z[ix],err[ix]
def subtract_fast(t,x):
    f=2*np.pi*(t-t.mean())/.534
    A=np.c_[np.cos(f),np.sin(f)]
    return x-A@np.linalg.lstsq(A,x,rcond=None)[0]
def observed(mode,channel,opt,sub):
    t,y,e=get(mode,channel)
    W,x,m,h,w=reference(t,y,e,opt)
    if opt=='fast':x=subtract_fast(t,x)
    a=finalize(x,m)
    z=[]
    for sign in (1,-1):
        g=best(t,sign*a,w,sub)
        for r in g:r.update(mode=mode,channel=channel,filter=opt,sign=sign,step=sub,n=len(t),scatter=m)
        z.extend(g)
        print(mode,channel,opt,sign,sub,round(g[0]['cpu'],3),g[0]['P'],g[0]['score']/m,g[0]['depth'],flush=True)
    d=BL/f'scan_{mode}_{channel}_{opt}_{sub}.csv'
    save(d,z)
def noise(t,x,m,rng,scheme,num):
    groupwidth={'night':1.,'half':.5,'two':2.,'point':.001,'cycle':.82}[scheme]
    idx=(t-t.min())[:,None]
    g=np.floor(idx/groupwidth+rng.random(num)).astype(int)
    if scheme=='cycle':
        # Independent circular shifts by cadence within blocks. The
        # cadences stay in place even across data gaps.
        out=np.empty((len(t),num))
        for j in range(num):
            for u in np.unique(g[:,j]):
                w=g[:,j]==u
                out[w,j]=np.roll(x[w],rng.integers(0,w.sum()))
        return out
    v=np.unique(g,return_inverse=True)[1].reshape(g.shape)
    s=np.where(rng.random((v.max()+1,num))<.5,-1.,1.)
    return x[:,None]*s[v,np.arange(num)[None,:]]
def null(mode,channel,opt,scheme,num,rep,tag):
    t,y,e=get(mode,channel)
    W,x,m,h,w=reference(t,y,e,opt)
    if opt=='fast':x=subtract_fast(t,x)
    x=finalize(x,m);x-=np.average(x,weights=w)
    import zlib
    seed=zlib.crc32(f'UK_0_{mode}_{channel}_{opt}_{scheme}_{rep}_{tag}'.encode())
    rng=np.random.default_rng(seed)
    v=noise(t,x,m,rng,scheme,num)
    out=[];total=0.
    for j in range(0,num,10):
        z=v[:,j:j+10]
        g,f,b,cpu=search(t,z,w);total+=cpu
        for k,r in enumerate(g[0]):
            a=stats_event(t,f,b,r,z[:,k],w)
            a.update(draw=j+k,seed=seed,mode=mode,channel=channel,filter=opt,scheme=scheme,rep=rep,tag=tag,
                     sd=m,normal=a['score']/m)
            out.append(a)
    print('null',mode,channel,scheme,rep,len(out),total,ma([x0['normal']for x0 in out]),flush=True)
    save(BL/f'null_{tag}_{mode}_{channel}_{opt}_{scheme}_{rep}.csv',out)
def main():
    BL.mkdir(exist_ok=True,parents=True)
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    job,tag,modes,channels,opts,more=list(sys.argv[1:7])
    keys=[(m,c,o,r)for m in modes.split(',')for c in channels.split(',')for o in opts.split(',')for r in more.split(',')]
    rep=i//len(keys)
    m,c,o,r=keys[i%len(keys)]
    if job=='scan':observed(m,c,o,int(r))
    elif job=='null':null(m,c,o,r,int(sys.argv[7]),rep,tag)
if __name__=='__main__':main()
