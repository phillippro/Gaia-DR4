"""Which velocities support the competing stellar periods?

Integrate offsets and correlated errors before deleting a date. Use an
independent contamination model which has at most one extra-noise night
per ground spectrograph. This is a robustness check against isolated
velocity excursions. The same experiment is applied on both sides of
each comparison. No night is selected by its fitted residual.
"""
from rv_cubature import *
import stellar_bands as sb
from scipy.linalg import solve_triangular
from ratio import drop

nulls={'n72':'s16','n13':'y347','n47':'k32'}
def projected(C,y):
    V=np.linalg.inv(C);v=V.sum(2)
    P=V-v[:,:,None]*v[:,None,:]/v.sum(1)[:,None,None]
    z=np.einsum('nij,nj->ni',P,y-y.mean(1,keepdims=True))
    return P,z
def cond(P,z,a):
    A=P[:,a,:][:,:,a];b=z[:,a]
    s,ld=np.linalg.slogdet(A)
    assert s.min()>0.
    v=np.linalg.solve(A,b[:,:,None])[:,:,0]
    return .5*(ld-len(a)*np.log(2.*np.pi)-np.sum(v*b,axis=1))
def full(C,y):
    f=solve_triangular(np.linalg.cholesky(C),np.c_[np.ones(len(y)),y-y.mean()],lower=True)
    x,z=f.T
    z=z-x*((x@z)/(x@x))
    return -.5*(np.linalg.slogdet(C)[1]+np.log(x@x)+z@z+(len(x)-1)*np.log(2.*np.pi))
def badcalc(C,y,scale):
    t=full(C,y);v=[]
    for i in range(len(C)):
        A=C.copy();A[i,i]+=scale**2
        v.append(full(A,y)-t)
    return np.logaddexp(0.,logsumexp(v)-np.log(len(C)))-np.log(2.)
def weigh(a,idx):
    l=logsumexp(a)
    if not np.isfinite(l):return (l,0.,1.)
    w=np.bincount(idx,weights=np.exp(a-l));return (l-np.log(len(a)),1./(w@w),w.max())
def get(m,g,x,r,j):
    if x in nulls:return reference(m,g,r,j)
    p,c=sb.inputA(x,r,j)
    with np.load(p) as f:return f['x'],f['meta'],probability(f['lw']),c
def main(x,r,side,N,tag):
    t0=time.time()
    b=nulls.get(x,x)
    key,which,k,_,_=sb.source(b)
    m,g=loadmodel(key,which,r)
    j=2*side+int(x not in nulls);h=HOSTS[j];n=m.nw;q=n+7*len(h)
    X,M,W,c=get(m,g,x,r,j)
    rng=np.random.default_rng(sb.idof(b,r,j)+949700)
    idx=resamp(W,N,rng)
    ids,rev=np.unique(idx,return_inverse=True)
    U=X[ids]
    R=residual(m,U,j)[rev]
    delta=np.zeros_like(R)
    if j%2:
        # Remove the extra A orbit only. Report the difference AFTER
        # subtracting an instrument mean, as in the likelihood.
        V=drop(U,0,n)
        delta=residual(m,V,j-1)[rev]-R
    d=m.d;scale=X[idx,q:];ncheck=0.
    assert m.k==k
    details=dict(key=key,case=which,hd=k,tag=tag,host=h or '0',model=j,slot=side,band=x,rep=r,
            N=N,seed=c['seed'],parent=len(ids))
    stats=[];records=[]
    grid=(10.,20.,40.,80.)
    cont={s:np.zeros(N) for s in grid}
    def stat(a,kind):
        z,e,p=weigh(a,idx)
        stats.append(dict(details,case_id=kind,ln=z,ess=e,peak=p,weak=int(e<200 or p>.05)))
    if j%2:
        e=X[idx,n+2]
        stat(np.log(3.*(1.-e)**2*.8/(1.-.2**3)),'beta13')
        stat(np.where(e<.35,np.log(.8/.35),-np.inf),'low_e')
    for i,name in enumerate(d['ins']):
        ix=np.flatnonzero(d['ii']==i)
        t=d['tr'][ix];err=d['er'][ix]
        y=R[:,ix];nobs=len(t)
        assert nobs>1
        E=np.eye(nobs);U0=np.diag(err**2);K=np.exp(-abs(t[:,None]-t[None,:])/10.)
        # Use integer MJD for the nightly grouping and retain individual
        # observations where more than one index falls on the same day.
        partitions=[]
        for lab in sorted(set(np.floor(t))):
            a=np.flatnonzero(np.floor(t)==lab)
            if len(a)>1:partitions.append(('joint',a))
        for lab in sorted(set(np.floor((t-51544.5)/365.25))):
            a=np.flatnonzero(np.floor((t-51544.5)/365.25)==lab)
            if 2<=len(a)<nobs:partitions.append(('year'+str(int(lab)+2000),a))
        one=np.zeros_like(y);resid=np.zeros_like(y);sd=np.zeros_like(y)
        gp=np.zeros((N,len(partitions)));marg={s:np.empty(N) for s in grid}
        for u in range(0,N,160):
            ix0=slice(u,u+160)
            sig=scale[ix0,6+i,None,None];red=scale[ix0,3,None,None]
            C=U0+sig**2*((1.-red)*E+red*K)
            P,z=projected(C,y[ix0])
            a=np.diagonal(P,axis1=1,axis2=2)
            assert a.min()>0.
            one[ix0]=.5*(np.log(a/(2.*np.pi))-z**2/a)
            resid[ix0]=z/a;sd[ix0]=1./np.sqrt(a)
            for col,(_,group) in enumerate(partitions):gp[ix0,col]=cond(P,z,group)
            for width in grid:
                gain=.5*((z*width)**2/(1.+a*width**2)-np.log1p(a*width**2))
                marg[width][ix0]=np.logaddexp(0.,logsumexp(gain,axis=1)-np.log(nobs))-np.log(2.)
            if u==0:
                y0=y[0];A=C[0];nom=full(A,y0)
                ncheck=max(ncheck,abs(marg[20.][0]-badcalc(A,y0,20.)))
                for k0 in [0,len(t)-1]:
                    yes=np.arange(len(A))!=k0
                    ncheck=max(ncheck,abs(nom-full(A[yes,:][:,yes],y0[yes])-one[0,k0]))
                if partitions:
                    yes=np.ones(len(A),bool);yes[partitions[0][1]]=False
                    ncheck=max(ncheck,abs(nom-full(A[yes,:][:,yes],y0[yes])-gp[0,0]))
        for width in grid:
            if name!='Gaia':
                cont[width]+=marg[width]
                stat(marg[width],'one_'+name+'_'+str(int(width)))
        for p,(label,a) in enumerate([('single',[j]) for j in range(nobs)]+partitions):
            z=one[:,p] if p<nobs else gp[:,p-nobs]
            w=probability(-z);l,eff,peak=weigh(-z,idx)
            row=dict(details,inst=name,kind=label,indices=' '.join(map(str,ix[a])),n=len(a),
                 t=np.mean(t[a]),low=min(t[a]),high=max(t[a]),log_predict=-l,eff=eff,peak=peak,
                 weak=int(eff<200 or peak>.05),velocity=np.mean(d['yr'][ix[a]]))
            if p<nobs:
                offset=w@resid[:,p]
                sigma=np.sqrt(w@(sd[:,p]**2+(resid[:,p]-offset)**2))
                row.update(error=err[p],conditional=offset,predictive_sd=sigma,deviation=offset/sigma,
                    model_effect=np.median(delta[:,ix[p]]),effect05=np.quantile(delta[:,ix[p]],.05),
                    effect95=np.quantile(delta[:,ix[p]],.95))
            records.append(row)
    for width in grid:stat(cont[width],'any_'+str(int(width)))
    assert ncheck<1.e-6,ncheck
    for s in stats:s.update(test_error=ncheck,elapsed=time.time()-t0)
    label=tag+'_'+x+'_'+str(r)+'_'+str(j)
    write('abdelete_'+label,records);write('abperturb_'+label,stats)
    print(x,r,j,len(records),ncheck,[(w['case_id'],round(w['ln'],2),round(w['ess'])) for w in stats if 'any_' in w['case_id']],time.time()-t0,flush=True)
if __name__=='__main__':
    _,menu,tag,N=sys.argv
    names=menu.split(',')
    k,s=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(names))
    r,side=divmod(k,2)
    main(names[s],r,side,int(N),tag)
