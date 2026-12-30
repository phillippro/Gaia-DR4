"""RV-only blind search of a second periodic signal on A.
Nuisances include the five local orbital derivatives, all velocity offsets
and the stated noise covariance. Thresholds are calibrated jointly over
all candidate periods under the fixed whitened null.
"""
from rvlong import *
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks
from scipy.linalg import qr
def local(name,case,tag='orbit'):
    d=dataset(name,case)
    g=Orb(d)
    with np.load(STORE/tag/f'{name}_{case}_0.npz')as f:
        x=f['x'];jit=f['jit'];z0=f['z0']
        assert list(f['sites'])==d.sites
    q=g.decode(z0[None,:])
    jac=np.eye(5)*.0001
    grad=(rv(d.t,g.decode(z0+jac))-rv(d.t,g.decode(z0-jac)))/.0002
    v=d.v-rv(d.t,q)[0]
    scales=np.sqrt(np.median(jit**2,axis=0))
    C=block_diag(*[b.C+b.R*j*j for b,j in zip(d.groups,scales)])
    Z=np.column_stack([np.array([r['site']==k for r in d.rows])for k in d.sites])
    A=np.c_[Z,grad.T]
    gls=solve_triangular(np.linalg.cholesky(C),np.eye(d.n),lower=True)
    Q,R=np.linalg.qr(gls@A)
    assert np.min(abs(R.diagonal()))>1.e-8
    # Orthonormal basis on the fully projected residual subspace.
    W=np.linalg.qr(gls@A,mode='complete')[0][:,A.shape[1]:].T@gls
    assert np.max(abs(W@A))<1.e-7
    y=W@v
    return d,g,q,scales,C,A,W,y
def signal(d,W,f):
    t=(d.t-2458500.)
    phi=T*f[:,None]*t[None,:]
    coef=np.sinc(f[:,None]*d.exposure)
    return (np.cos(phi)*coef)@W.T,(np.sin(phi)*coef)@W.T
def score(d,W,y,f,design=False):
    c,s=signal(d,W,f)
    r11=np.sqrt((c*c).sum(1))
    a=c/r11[:,None]
    r12=(s*a).sum(1)
    v=s-a*r12[:,None];r22=np.sqrt((v*v).sum(1))
    b=v/r22[:,None]
    first=a@y;second=b@y
    stat=first**2+second**2
    sig=second/r22;co=(first-sig*r12)/r11
    if design:return a,b
    return stat,co,sig
def refine(d,W,y,f,df):
    def fun(v):return -score(d,W,y,np.array([v]))[0][0]
    opt=minimize_scalar(fun,method='bounded',bounds=(f-df,f+df),options=dict(xatol=2.e-12))
    h=opt.x
    s,co,si=score(d,W,y,np.array([h]))
    return dict(f=h,period=1./h,z=s[0],cos=co[0],sin=si[0],K=np.hypot(co[0],si[0]))
def bank(tspan,lo,hi,dense):
    span=(1./lo-1./hi)*tspan
    return np.linspace(1./hi,1./lo,1+int(np.ceil(dense*span)))
def scan(name,case,tag,sim,dense,run):
    start=time.time();d,g,q,scales,C,A,W,y=local(name,case)
    B=np.ptp(d.t);f=bank(B,.50,300.,dense);df=f[1]-f[0]
    seed=nums(f'scan_{name}_{case}_{sim}_{dense}_{run}')
    rg=np.random.default_rng(seed);noise=rg.normal(size=(len(y),sim))
    noise/=np.sqrt(np.sum(noise**2,axis=0)/len(y))[None,:]
    which=[('all',.5,300.),('short',.5,40.),('long',10.,300.),('rot',27.,55.)]
    maxsim={k:np.zeros(sim)for k,_,_ in which}
    SS=np.empty(len(f));CA=SS.copy();SA=SS.copy()
    cache=STORE/'scan';cache.mkdir(exist_ok=True)
    file=cache/f'{name}_{case}_{run}.npz'
    for i in chunks(f,1536):
        a,b=score(d,W,y,f[i],True)
        SS[i],CA[i],SA[i]=score(d,W,y,f[i])
        if not sim:continue
        r=(a@noise)**2+(b@noise)**2
        for k,lo,hi in which:
            j=(f[i]>=1./hi)&(f[i]<=1./lo)
            if j.any():maxsim[k]=np.maximum(maxsim[k],r[j].max(axis=0))
    sy=np.sqrt((y@y)/len(y))
    events=[]
    for lab,lo,hi in which:
        ids=np.where((1./f>=lo)&(1./f<=hi))[0];j=ids[SS[ids].argmax()]
        row=dict(key=name,model=case,run=run,seed=seed,range=lab,n=d.n,tspan=B,steps=len(f),df=df,dense=dense,sim=sim,std=sy,
                 period=1./f[j],z=SS[j],power=SS[j]/sy**2,K=np.hypot(CA[j],SA[j]))
        if sim:
            scores=maxsim[lab]
            row.update(q95=np.quantile(scores,.95),q99=np.quantile(scores,.99),tail=sum(scores>=row['power']),p=(1.+sum(scores>=row['power']))/(1.+sim))
        row.update(sec=time.time()-start)
        events.append(row)
    fn=f'{name}_{case}_{run}';folder=OUT/tag;folder.mkdir(exist_ok=True,parents=True)
    save(folder/f'blind_{fn}.csv',events)
    if sim:np.savez_compressed(file,**maxsim)
    if run==0:
        # Select frequency-separated local maxima. The simulation
        # statistics use the discrete grid exactly, with no refinement.
        top=[];peaks=find_peaks(SS)[0]
        for j in peaks[np.argsort(-SS[peaks])]:
            if all(abs(f[j]-p['f'])*B>1.0 for p in top):
                v=refine(d,W,y,f[j],df)
                v.update(key=name,model=case,rank=len(top)+1,power=v['z']/sy**2)
                top.append(v)
                if len(top)==60:break
        save(folder/f'peaks_{name}_{case}.csv',top)
        fixed=2.34771822
        alt=[]
        for period in [fixed,37.245,41.42,35.,45.,61.,73.,84.,19.,1.,2.,27.,50.,29.53059]:
            q,co,si=score(d,W,y,np.array([1./period]))
            alt.append(dict(key=name,model=case,period=period,z=q[0],power=q[0]/sy**2,cos=co[0],sin=si[0],K=np.hypot(co[0],si[0])))
        save(folder/f'fixed_{name}_{case}.csv',alt)
        np.savez_compressed(cache/f'curve_{name}_{case}.npz',f=f,z=SS/ sy**2,CA=CA,SA=SA)
    print(case,run,[(q['range'],round(q['period'],6),round(q['power'],3),q.get('p',0.))for q in events],time.time()-start,flush=True)
if __name__=='__main__':
    name,tag,models,sim,dense=sys.argv[1:6];g=models.split(',')
    r,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID','0')),len(g))
    if len(sys.argv)>6:r+=int(sys.argv[6])
    scan(name,g[j],tag,int(sim),int(dense),r)
