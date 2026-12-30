"""Independent predictive evaluation of the proposed 2027 combinations.
Thresholds are fixed from the training null mixture, then applied to synthetic
observations from independent posterior realizations. No use of measured 2027 flux.
"""
from plan_choose import *
from scipy.special import ndtri
from scipy.stats import rankdata
def simulate(tag,reps,h,rng,n):
    w=[];cache=[]
    for r in reps:
        with np.load(filename(tag,r)) as z:
            w.append(float(z['z_'+h]))
            R=z['rv_'+h];xy=z['sky_'+h].reshape(len(R),-1)
            cache.append((R,z['tril_'+h],xy,z['model_'+h],z['law_'+h]))
    counts=rng.multinomial(n,np.exp(w-logsumexp(w)))
    a=[];ii,jj=np.tril_indices(N)
    for (R,L,S,J,K),c in zip(cache,counts):
        ix=rng.integers(0,len(R),size=c)
        u=np.empty((c,N));u[:]=R[ix]
        for p in range(0,c,4096):
            q=slice(p,p+4096)
            l=np.zeros((len(u[q]),N,N));l[:,ii,jj]=L[ix[q]]
            u[q]+=(l@rng.normal(size=(len(l),N,1)))[:,:,0]
        a.append(np.c_[u,S[ix],J[ix],K[ix]])
    x=np.concatenate(a)
    return x[:,:3*N],x[:,-2:].astype(int)
def proj(r,i,resets=False):
    if not resets:return relation(r,i)
    Q=[]
    for a in [np.array([j for j in r if DATES[j]<'2027-06'],int),
              np.array([j for j in r if DATES[j]>='2027-06'],int)]:
        if len(a)>=2:Q.append(relation(a,()))
    if i:Q.append(relation((),i))
    return np.vstack(Q) if Q else None
def projection(r,i,formal,s,resets=False):
    a=proj(r,i,resets)
    if a is None:return
    assert np.max(abs(a@a.T-np.eye(len(a))))<1.e-9
    use=np.nonzero((a!=0.).any(axis=0))[0]
    A=a[:,use]
    v=np.r_[np.full(N,formal),np.full(2*N,s)][use]
    return A,use,v
def score(x,y):
    def element(p):
        z,K=p;sign,t=np.linalg.slogdet(K);assert sign>0.
        return z,np.linalg.inv(K),t
    a,b,c=element(x);d,e,f=element(y)
    def go(r):
        neg=r-a;pos=r-d
        return .5*(c-f+(neg*(neg@b)).sum(1)-(pos*(pos@e)).sum(1))
    return go
def run(k,n=49152):
    stage,k=divmod(k,18)
    pair,j=divmod(k,9)
    t,sig=divmod(j,3)
    tag=TAGS[t];negative,positive=PAIRS[pair]
    plans=read('design_selected_%d'%(sig+stage*3))
    rng=np.random.default_rng(878731+k+stage*39)
    ref=[mix_moments(tag,TRAIN,h) for h in (negative,positive)]
    # Mixing independently normalized replications is done in evidence units.
    train,_=simulate(tag,TRAIN,negative,rng,2*n)
    V=rng.standard_normal(train.shape)
    draws=[]
    for rep in TEST:
        for h in [negative,positive]:
            a,labels=simulate(tag,[rep],h,rng,n)
            draws.append((a,labels,rng.normal(size=a.shape)))
    table=[];coef=[]
    for case,row in enumerate(plans):
        r,i=[tuple(map(int,row[key].split())) for key in ('rv','images')]
        formal,sd=float(row['sigma']),float(row['sky'])
        for reset in [0,1]:
            if reset and (not r or DATES[r[0]][5:7]>'06' or DATES[r[-1]][5:7]<'06'):continue
            mat=projection(r,i,formal,sd,reset)
            if mat is None:continue
            H,use,v=mat
            def transform(p):
                m,K=p
                return H@m[use],H@(K[np.ix_(use,use)]+np.diag(v*v))@H.T
            base=[transform(p) for p in ref]
            sc=score(*base)
            def apply(x,noise):return sc((x[:,use]+noise[:,use]*v)@H.T)
            C=apply(train,V)
            if not reset:
                change=transform(ref[1])[0]-transform(ref[0])[0]
                assert np.all(np.isfinite(change))
            for l,rep in enumerate(TEST):
                y,lab,U=draws[2*l];z,lz,W=draws[2*l+1];a,b=apply(y,U),apply(z,W)
                auc=(rankdata(np.r_[a,b])[n:].mean()-(n+1)*.5)/n
                g=dict(tag=tag,comparison=positive,split=rep,case=case,reset=reset,n=n,
                    dates=row['dates'],images=row['image_dates'],plan=row['plan'],criterion=row['criterion'],
                    nRV=len(r),nSky=len(i),formal=formal,sd=sd,rank=len(H),
                    AUC=auc,balanced=.5*((a<=0.).mean()+(b>0.).mean()),FP0=(a>0.).mean(),TP0=(b>0.).mean())
                for level in [1,5]:
                    cut=np.quantile(C,1.-level/100.)
                    g.update({'cut%d'%level:cut,'FP%d'%level:(a>cut).mean(),'TP%d'%level:(b>cut).mean()})
                    if level==1:
                        for host in [0,1]:
                            p=lab[:,0]%2==host;q=lz[:,0]%2==host
                            for typ,other,mask in (('FP',a,p),('TP',b,q)):
                                g[typ+'_host%d'%host]=(other[mask]>cut).mean() if mask.sum()>200 else ''
                table.append(g)
    save(('design_validation_' if stage==0 else 'design_test2_')+'%02d.csv'%k,table)
    print(k,len(table),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))

