"""What would the measured angular calibration and a real orbit do?

Sign-resample the residuals of a common flexible angular model by time
block. Replay the fitted static pattern, a projected circular orbit
alone, and their sum on the true detector sampling. Reduce each mock
with and without the angular correction. The signal and distortion
templates came from these data, so this checks distinguishability,
not a distribution of new discoveries.
"""
from host_cv import *
class Search:
    def __init__(self,y,step,P):
        self.y=y
        f,cap=freqs(y,125.,13.,step)
        self.freq=f;self.cap=cap;self.P=P
        self.index=int(np.argmin(abs(1./f-P)))
        assert abs(1./f[self.index]-P)<1.e-7
        H,M=basis(y,1,f)
        self.H=H;self.M=M.reshape(-1,y.n)
        self.lam=np.linalg.eigvalsh(H)[:,0]
        self.U=np.linalg.inv(np.linalg.cholesky(H))
    def evaluate(self,rhs):
        stats=[];maxerr=0.;n=0
        H=self.H;f=self.freq;cap=self.cap
        for i in range(0,rhs.shape[1],32):
            B=(self.M@rhs[:,i:i+32]).reshape(len(H),4,-1)
            b=-B.transpose(0,2,1)
            power=np.sum((self.U@B)**2,axis=1)
            hi=upper(b,power,self.lam[:,None],cap[:,None])
            v,ix,x,err,count=maximize(H,b,cap,hi)
            maxerr=max(maxerr,err);n+=count
            j=np.full(len(ix),self.index)
            p,*_=capped(H[j],b[self.index],cap[j])
            assert max(p-v)<1.2e-6
            m=np.linalg.svd(x.reshape(-1,2,2),compute_uv=False)[:,0]/cap[ix]*13.
            stats.append(np.c_[1./f[ix],v,p,m])
        return np.vstack(stats),maxerr,n
def setup_resampling(a,model,case,group,n,seed):
    f=setup(a,model,'scan')
    full=Subset(f,'joint')
    r=setup(a,model,case)
    y=Subset(r,'joint')
    j=np.array([f.design.index(z)for z in r.design])
    ix=np.r_[0,j+1,f.m+1,f.m+2]
    assert np.max(abs(f.H[:,ix,:][:,:,ix]-r.H))<1.e-6
    assert full.rank==full.m and y.rank==y.m
    g,K,V,D=y.b[1]
    g0=full.b[1][0]
    b=full.beta[:,j]
    # Full-model score residuals projected onto the fitted submodel.
    rng=np.random.default_rng(seed)
    t=np.unique(np.floor(y.t/group),return_inverse=True)[1]
    flip=rng.choice([-1.,1.],size=(max(t)+1,n))[t]
    noise=g0[:,None]*flip-V@y.inv@(b.T@flip)
    static=g-g0
    # Explicit score from omitted nuisance columns.
    off=np.delete(np.arange(f.m),j)
    h=full.b[1][2][:,off]@full.cal[off]
    B=y.inv@(full.H[:,1:y.meta,1+off].sum(0)@full.cal[off]) if len(off)else np.zeros(y.m)
    test=max(abs(static-(-h+V@B)))
    assert test<2.e-5,test
    P,x=waveform();M=harmonic(y.t,y.U,1./P)[0]
    S=-K@(M@x)
    # Isotropic orientations, random phase and a fixed semimajor axis.
    h=rng.uniform(-1.,1.,n);w=rng.random(n)*T;o=rng.random(n)*T
    c,d=np.cos(o),np.sin(o);q,z=np.cos(w),np.sin(w)
    X=np.linalg.norm(x.reshape(2,2),2)*np.array([c*q-d*h*z,d*q+c*h*z,-c*z-d*h*q,-d*z+c*h*q])
    random=-K@(M@X)
    return y,noise,static,S,random,test
def experiment(tag,model,case,group,n,step):
    a=host('h30');seed=zlib.crc32(f'recover_{group}_{n}'.encode())
    y,N,D,S,R,check=setup_resampling(a,model,case,group,n,seed)
    P,x=waveform();fit=Search(y,step,P)
    stem=f'{model}_{case}_{group}.csv'
    d=WIN/tag;d.mkdir(exist_ok=True)
    lab=dict(tag=tag,model=model,setup=case,group=group,seed=seed,n=n,check=check,period=P,nfreq=len(fit.freq))
    rows=[];summary=[]
    obs,_,_=fit.evaluate(y.b[1][0][:,None])
    for name,v in [('null',N),('orbit',N+S[:,None]),('random',N+R),('mass8',N+R*(8./13.)),
                   ('scan',N+D[:,None]),('joint',N+(D+S)[:,None])]:
        if case=='scan'and name in ('scan','joint'):
            result,maxerr,ne=known[name]
        else:
            result,maxerr,ne=fit.evaluate(v)
        if name=='null':
            cut=np.quantile(result[:,1],.99);known={'scan':(result,maxerr,ne)}
        elif name=='orbit':known['joint']=(result,maxerr,ne)
        p,b,f,m=result.T
        close=abs(1./p-1./P)<.5/np.ptp(y.t)
        alias=abs(1./p-2./P)<1./np.ptp(y.t)
        q=dict(**lab,input=name,gap=maxerr,actualP=obs[0,0],actual=obs[0,1],actual_fixed=obs[0,2],
               false_cut=cut,hit=np.mean(b>cut),located=np.mean(close),harmonic=np.mean(alias),
               recover=np.mean((b>cut)&close),strong=np.mean(b>=obs[0,1]),fixed=np.mean(f>=obs[0,2]),
               power50=np.median(b),power95=np.percentile(b,95.),fixed50=np.median(f))
        print(model,case,name,*[round(q[k],4)for k in ('actual','actual_fixed','false_cut','hit','located','recover','strong','fixed')],flush=True)
        summary.append(q)
        for i,row in enumerate(result):
            rows.append(dict(model=model,setup=case,group=group,input=name,draw=i,P=row[0],peak=row[1],
                        power=row[2],mass=row[3],close=int(close[i]),passed=int(b[i]>cut)))
    save(d/('summary_'+stem),summary)
    save(d/('draws_'+stem),rows)
if __name__=='__main__':
    tag,models,cases,groups,n,step=sys.argv[1:7]
    jobs=list(product(models.split(','),cases.split(','),map(float,groups.split(','))))
    experiment(tag,*jobs[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(n),int(step))
