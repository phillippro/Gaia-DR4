"""Predict a satellite-only Tycho position from Gaia and spectroscopy.

Use old positions in the same tangent plane as the Gaia measurements.
No Tycho proper motions and no TGAS astrometry. T1 and T2 are alternatives,
never additional independent measurements of the same source.
"""
from inner_field import *
from scipy.linalg import cho_factor,cho_solve
from functools import lru_cache
TY=ct.CDLL(str(HERE/'oldsky_fast.so'))
TY.oldsky.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_int,ptr,ptr]
TY.oldsky.restype=ct.c_int
def match(h,source,noise,mean=True):
    assert h.ng==h.nGaia and h.key in ('w13','w03','w32')
    rows=[x for x in vf.rd(HERE/'oldsky/points.csv')if x['key']==h.key and x['catalog']==source]
    r,=rows
    assert float(r['distance'])<180.
    b=np.array([float(r[k])for k in ('east','north')])
    t=(np.array([float(r[k])for k in ('epoch_e','epoch_n')])-2017.5)*Y
    gp=h.data[:,8]-1.;day=h.data[:,0];d=1.+t*((day@gp)/(day@day))
    b-=h.corr[:2]+(d*t/Y)*h.corr[2:4]
    X=np.zeros((2,11));X[:,0]=t;X[:,1:3]=np.eye(2);X[:,3]=b;X[:,4]=1.;X[:,8]=d
    a,b,c=(float(r[k])for k in ('sx','sy','rxy'));C=np.array([[a*a,c*a*b],[c*a*b,b*b]])
    C+=np.eye(2)*noise**2
    if source=='T1':
        # The T1 position is correlated with its historical parallax.
        # The 3x3 marginal covariance discards both proper motions.
        pi,sp,x,y=(float(r[k])for k in ('pi','sp','rxp','ryp'))
        C=np.array([[C[0,0],C[0,1],a*sp*x],[C[1,0],C[1,1],b*sp*y],[a*sp*x,b*sp*y,sp**2]])
        X=np.vstack((X,[0.,0.,0.,pi,1.,1.,0.,0.,1.,0.,0.]))
        assert abs(float(r['epoch_e'])-1991.25)<1.e-6
    h.C=C;n=len(C);h.mean44=(h.key=='w13' and mean)
    h.data=np.ascontiguousarray(np.vstack([h.data,X]))
    h.xy=[(s,np.vstack([f,np.zeros((n,4))]))for s,f in h.xy]
    h.ng+=n;h.ntail=n;h.rebuild()
    h.Linv=np.ascontiguousarray(solve_triangular(np.linalg.cholesky(C),np.eye(n),lower=True))
    h.engine.wd_attach_plate(h.ptr,n,h.Linv.ctypes.data)
    h.tags.add('ps')
    return h
def exact(h,z,mask):
    if not getattr(h,'mean44',False):return solve(h,z,mask)
    assert (z[:,2]>0.).all()
    out=np.empty((len(z),5))
    ret=TY.oldsky(h.ptr,len(z),mask,1,np.ascontiguousarray(z),out)
    assert ret==0 and np.isfinite(out).all()
    return out
def fresh(h,z,mask,conditional=False):
    h.model=mask&3;h.u[14:28]=z[2:16]
    D,y,C=h.design(np.log(z[:2]/.006)/9.)
    f=h.extra+6
    if mask&1 and getattr(h,'mean44',False):
        m=h.data[h.nGaia:];q=z[2:9]
        ref=check.matrix(q)[:2].T
        old=check.orbit(m[:,0],*q[:3])[0]
        delta=(np.array([-1.5*q[1],0.])-old)@ref
        D[h.nGaia:h.ng,f]+=m[:,8]*(m[:,1:3]*delta).sum(1)
    if mask&4:
        q=z[16:]
        t,u,v,_,_,_,_,b,d,_,_=h.data.T
        pos=check.orbit(t,*q[:3])[0]@check.matrix(q).T
        D[:len(t),f]+=(u*pos[:,0]+v*pos[:,1])*d*(1.-b)
    Z=np.zeros((h.extra,D.shape[1]+1));Z[:,:h.extra]=np.eye(h.extra)
    def gls(take):
        ref=C[np.ix_(take,take)]
        A=solve_triangular(np.linalg.cholesky(ref),np.c_[D[take],y[take]],lower=True)
        A=np.vstack([A,Z])
        Q,R=np.linalg.qr(A[:,:-1]);r=A[:,-1]-Q@(Q.T@A[:,-1])
        beta=solve_triangular(R,Q.T@A[:,-1])
        l=-np.log(abs(R.diagonal())).sum()-.5*(np.linalg.slogdet(ref)[1]+r@r+(len(take)-h.K)*np.log(T))
        return np.array([l,beta[f],r@r,beta[h.extra],beta[h.extra+1]]),beta,R
    ids=np.arange(len(y));allq,beta,R=gls(ids)
    if not conditional:return allq
    tail=np.arange(h.nGaia,h.ng)
    base,x,B=gls(np.delete(ids,tail))
    z=y[tail]-D[tail]@x
    W=solve_triangular(B.T,D[tail].T,lower=True)
    V=h.C+W.T@W
    q=z@np.linalg.solve(V,z)
    prob=-.5*(q+np.linalg.slogdet(V)[1]+len(tail)*np.log(T))
    assert abs(allq[0]-base[0]-prob)<1.e-5
    return z,V,prob,q
def verify(h,z,mask,out):
    err=max(np.max(abs(fresh(h,z[j],mask)-out[j]))for j in [0,len(z)//4,len(z)//2,len(z)-1])
    assert err<2.e-5,err
    return err
def predict(key,frame,case,tag,rep,power):
    seed=vf.nums('old13'+key+frame+case+str(rep));rg=np.random.default_rng(seed)
    v,unique,ess=anchor(key,frame,case,rep,1<<power,rg)
    z=v['z'];R=v['keep'];n=len(z)
    rows=[]
    for source,noise,mean in [('T2',3.,True),('T2',8.,True),('T2',14.,True),('T1',1.5,True),('T1',4.,True),('T1',8.,True),('T2',3.,False),('T1',1.5,False)]:
        if not mean and key!='w13':continue
        h=match(build(key,frame),source,noise,mean)
        out=exact(h,z,1);qr=verify(h,z,1,out)
        x=out[:,0]-R[:,0];w=vf.norm(x)
        r=dict(key=key,frame=frame,rv=case,rep=rep,seed=seed,N=n,unique=unique,base_ess=ess,catalog=source,extra=noise,mean_fast=int(h.mean44),
               qr=qr,logz=vf.logmean(x),ess=1./(w@w),peak=w.max(),halves=abs(vf.logmean(x[n//2:])-vf.logmean(x[:n//2])))
        for l,q in [('mass',v['mass']),('pi',out[:,1]),('period',v['x'][:,0]),('ja',z[:,0])]:
            vf.qstats(r,l,q,w)
        take=np.arange(0,n,max(1,n//128))
        det=[fresh(h,z[j],1,True)for j in take]
        pairs=np.array([t[0] for t in det]);V=np.mean([t[1]for t in det],0)+np.cov(pairs.T)
        test=max(abs(x[j]-t[2])for j,t in zip(take,det));assert test<2.e-5
        mu=pairs.mean(0)
        r.update(test=test,east=mu[0],north=mu[1],sigma_e=np.sqrt(V[0,0]),sigma_n=np.sqrt(V[1,1]),cov=V[0,1],
                residual_2d=np.sqrt(mu[:2]@np.linalg.solve(V[:2,:2],mu[:2])))
        rows.append(r)
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    vf.save(path/f'{key}_{frame}_{case}_{rep}.csv',rows)
    print(key,frame,[(a['catalog'],a['extra'],round(a['logz'],3),round(a['residual_2d'],3),round(a['ess']))for a in rows],flush=True)
if __name__=='__main__':
    tag,conf,power=sys.argv[1:4];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));a=conf.split(',');rep,j=divmod(i,len(a))
    predict(*a[j].split('/'),tag,rep,int(power))
