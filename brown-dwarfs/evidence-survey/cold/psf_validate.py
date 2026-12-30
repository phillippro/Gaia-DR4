"""Blind training and validation on independent visits.

Initialize binary geometry exclusively with the training sample. Carry
the fitted prediction to disjoint visits without refitting trajectory
or optical response there. The image likelihood here is a robust
profile diagnostic, so compare losses for the same held-out CCDs only.
"""
from psf_pair import *
from scipy.optimize import differential_evolution

def seed(u,ok):
    # Linear orientation and projected separation seed from the
    # independent moment estimator. Its sign is initially arbitrary.
    ix=np.flatnonzero(ok&u.ok)
    Z=u.Z[ix];S=Z[:,7];U=unit(Z[:,5])
    t=Z[:,4]/Y-7.5;X=D(t,U,2)/S[:,None]
    a,s=u.residual()
    y=a[ix];err=np.hypot(s[ix],.052)
    j=np.unique(u.ids[ix],return_inverse=True)[1]
    w=1./np.bincount(j)[j]
    def score(p):
        r=(y-p[-1]-.24*(X@p[:4])**2)/err
        return w@np.log1p(r**2)
    obs=zlib.crc32(u.ids[ix].tobytes())
    lim=[(-140.,140.),(-140.,140.),(-55.,55.),(-55.,55.),(-.13,.13)]
    r=differential_evolution(score,lim,seed=obs,tol=1.e-6,maxiter=130,popsize=9,polish=True)
    x=r.x[:4]
    if x[1]<0.:x*=-1.
    return x,r.fun
def prep(u,k,held):
    n=cats(k)
    if held>=0:
        t=u.group==held
        v=Training(u.Z[t],u.ids[t],u.y[t],k,u.method);v.set(u.coeff);v.fit(10)
        return v
    return u
def fit_one(u,mod,I,x,seeded):
    a=Shape(u,mod,I)
    start=a.start.copy()
    if a.f and seeded:
        start[:min(a.f,4)]=x[:min(a.f,4)]
        start[a.f]=np.log(.70)
    p=a.fit(start)
    e,g=a.verify(p)
    return a,p,e,g
def one(tag,source,k,method,split,held,mods):
    u=prep(load(source,k,method,-1 if held<0 else held%4),k,held)
    I=subset(u,split)
    assert split in ('low','high')or not (set(u.ids[I])&set(u.ids[~I]))
    if sum(I)<38 or sum(~I)<21:
        raise ValueError((k,held,sum(I),sum(~I)))
    seeded=(k!='A34' or held>=0)
    x,y=seed(u,I) if seeded else (np.array(props(k)[:4]),np.nan)
    lab=dict(tag=tag,source=source,code=k,method=method,train=split,held=held,
           seedE=x[0],seedN=x[1],seedvE=x[2],seedvN=x[3],seed_loss=y)
    print(lab,flush=True)
    rows=[];scores={}
    for mod in mods.split(','):
        a,p,e,g=fit_one(u,mod,I,x,seeded)
        t=Shape(u,mod,~I)
        assert a.num==t.num
        t.residual(p)
        z=dict(**lab,model=mod,verify=e,gradient=g,**describe(a,p))
        rows+=[dict(**z,sample='fit',**metrics(a,p)),dict(**z,sample='test',**metrics(t,p))]
        scores[mod]=t.score
        print(k,split,mod,sum(t.score),z['sep_mid'],z['ratio'],z['status'],flush=True)
    summary=[]
    for i in sorted(set(u.ids[~I])):
        h=u.ids[~I]==i
        r=dict(code=k,method=method,train=split,held=held,tid=i,n=sum(h))
        for k0,b in scores.items():r[k0]=sum(b[h])
        summary.append(r)
    d=WIN/tag;d.mkdir(exist_ok=True)
    name=f'{k}_{method}_{split}_{held}.csv'
    save(d/('fit_'+name),rows)
    save(d/('visit_'+name),summary)
if __name__=='__main__':
    tag,source,codes,methods,splits,held,mods=sys.argv[1:8]
    a=list(product(codes.split(','),methods.split(','),splits.split(',')))
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    if held=='all':a=[(*q,j)for q in a for j in range(cats(q[0]))]
    else:a=[(*q,int(held))for q in a]
    one(tag,source,*a[i],mods)

