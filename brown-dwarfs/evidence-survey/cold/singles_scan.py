"""Blind Doppler controls in the four additional stellar fields.

Calibrate the observed maximum on the actual period grid against two
fixed-covariance nulls. One preserves every instrument's residual norm.
Use only wide windows for the integer-day SOPHIE records on HIP 65121.
"""
from rvscan import *
from scipy.linalg import block_diag
from scipy.optimize import minimize_scalar
def basis(b,v):
    x=v[b.sl]
    a=(x@b.proj)**2
    L=b.l0-.5*a@b.a
    prob=norm(L)
    jt=np.interp(.50,prob.cumsum()-.5*prob,b.j)
    W=b.proj.T/np.sqrt(1.+b.lin*jt**2)[:,None]
    C=b.C+b.R*jt**2
    unit=np.ones(len(x));h=np.linalg.solve(C,np.c_[x,unit])
    r=x-unit*(unit@h[:,0])/(unit@h[:,1])
    err=abs((W@x)@(W@x)-r@np.linalg.solve(C,r))
    assert err<1.e-6 and np.max(abs(W@unit))<1.e-9
    c=dict(site=b.name,rows=len(x),span=np.ptp(b.t),median_err=np.median(b.err),
           rms=np.std(x),jitter=jt,std=np.sqrt(np.mean((W@x)**2)),norm=np.linalg.norm(W@x),check=err)
    return W,c
def stats(d,W,f,y):
    c,s=signal(d,W,f);q=np.sqrt((c*c).sum(1));q[q<1.e-10]=np.inf
    a=c/q[:,None];r=(a*s).sum(1);b=s-r[:,None]*a
    t=np.sqrt((b*b).sum(1));t[t<1.e-10]=np.inf
    b/=t[:,None]
    X=a@y;Y=b@y
    u=Y/t;v=(X-u*r)/q
    return X**2+Y**2,np.hypot(u,v),a,b
def run(key,model,tag,dense,sim,rep):
    start=time.time();d=dataset(key,model);B=np.ptp(d.t)
    seed=nums('suns1'+key+model+str(rep))
    rg=np.random.default_rng(seed)
    nsite=len(d.groups)
    rows=[basis(g,d.v)for g in d.groups]
    W=block_diag(*[r[0]for r in rows]);y=W@d.v
    noise=rg.normal(size=(len(y),sim))
    noise/=np.sqrt(np.mean(noise**2,0))
    sy=np.sqrt(np.mean(y*y));site=noise.copy()
    pos=0
    for q,b in rows:
        h=slice(pos,pos+len(q));pos+=len(q)
        site[h]*=np.linalg.norm(y[h])/np.linalg.norm(site[h],axis=0)
    assert pos==len(y)
    both=np.column_stack([noise,site/sy])
    y/=sy
    lo=10. if key=='w20'else .50
    f=bank(B,lo,4000.,dense)
    Q=np.empty(len(f));K=Q.copy()
    bands=[('all',lo,300.),('wide',10.,300.),('years',300.,4000.)]
    if key!='w20':bands+=[('short',.50,40.)]
    if key=='w32':bands+=[('rot',6.,10.)]
    best={k:np.zeros(2*sim)for k,a,b in bands}
    for s in chunks(f,1024):
        Q[s],K[s],a,b=stats(d,W,f[s],y)
        Z=(a@both)**2+(b@both)**2
        for lab,x1,x2 in bands:
            j=(f[s]>=1./x2)&(f[s]<=1./x1)
            if j.any():best[lab]=np.maximum(best[lab],np.max(Z[j],0))
    head=dict(key=key,model=model,rep=rep,n=d.n,sites=nsite,span=B,ngrid=len(f),seed=seed,dense=dense,std=sy)
    folder=OUT/tag;folder.mkdir(exist_ok=True,parents=True)
    fn=key+'_'+model
    if rep==0:
        save(folder/('sites_'+fn+'.csv'),[{**head,**r[1]}for r in rows])
        cache=STORE/'scan';cache.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(cache/('curve_'+fn+'.npz'),f=f,z=Q,amplitude=K*sy,sites=d.sites,jit=[r[1]['jitter']for r in rows])
    out=[];peaks=[]
    for lab,a,b in bands:
        ids=np.flatnonzero((f>=1./b)&(f<=1./a))
        i=ids[np.argmax(Q[ids])]
        vals=best[lab]
        row=dict(**head,band=lab,p=1./f[i],K=K[i]*sy,power=Q[i],sim=sim,tail=sum(vals[:sim]>=Q[i]),tail_site=sum(vals[sim:]>=Q[i]),
            q99=np.quantile(vals[:sim],.99),q99_site=np.quantile(vals[sim:],.99),seconds=time.time()-start)
        out.append(row)
        if rep==0:
            candidates=ids[find_peaks(Q[ids])[0]]
            freq=[]
            for j in candidates[np.argsort(-Q[candidates])]:
                if any(abs(f[j]-t)*B<1. for t in freq):continue
                freq.append(f[j]);peaks.append(dict(key=key,model=model,band=lab,rank=len(freq),P=1./f[j],K=K[j]*sy,power=Q[j]))
                if len(freq)==30:break
    if peaks:save(folder/('peaks_'+fn+'.csv'),peaks)
    save(folder/('blind_'+fn+f'_{rep}.csv'),out)
    print(key,model,rep,[(r['band'],round(r['p'],4),r['tail'],r['tail_site'])for r in out],time.time()-start,flush=True)
if __name__=='__main__':
    tag,conf,dense,sim=sys.argv[1:5]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));c=conf.split(',');rep,j=divmod(i,len(c))
    run(*c[j].split('/'),tag,int(dense),int(sim),rep)

