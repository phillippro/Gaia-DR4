"""Held-out tests of simple decisions without reweighting uncertain tails.

The score is fixed from the training predictive mean and covariance. Neither
Gaussianity nor a calibrated interpretation as odds is required. Evaluate the
thresholds on held-out simulations from the full posterior mixture, including
the conditional process and the stellar orbit. Both new channels on a test
star are sampled at the same orbital state. Also include a radial cut in mas.
"""
from joint_future import *
def covariance_total(pack,H,err,s):
    m,C,w=observed(pack,H,np.full(6,err**2))
    x=np.c_[m,pack['diff']];a=np.exp(w)
    p=a@x
    D=x-p;V=(D*a[:,None]).T@D
    V[:-2,:-2]+=np.tensordot(a,C,axes=(0,0))
    V[-2:,-2:]+=np.eye(2)*(2.*s*s)
    return p,V
def draw(pack,rng,n):
    t=rng.choice(len(pack['mean']),size=n,p=np.exp(pack['lw']))
    rv=pack['mean'][t]+np.einsum('nij,nj->ni',np.linalg.cholesky(pack['cov'])[t],rng.normal(size=(n,6)))
    return rv,rng.normal(size=(n,6)),pack['diff'][t],rng.normal(size=(n,2))*np.sqrt(2.),pack['model'][t].astype(int)
def trial(rows,H,err,s):
    u,g,x,h,j=rows
    return np.c_[(u+g*err)@H.T,x+h*s]
def classifier(db,which):
    def train(a):
        mu,C=a
        d=slice(None,-2) if which=='RV' else slice(-2,None) if which=='sky' else slice(None)
        V=C[d,d]
        c=np.linalg.cholesky(V)
        L=np.linalg.inv(c)
        def logp(x):
            z=(x[:,d]-mu[d])@L.T
            return -0.5*(z*z).sum(1)-np.log(c.diagonal()).sum()
        return logp
    if which=='radius':
        return lambda x:np.hypot(x[:,-2]-db[0][0][-2],x[:,-1]-db[0][0][-1])
    a,b=map(train,db)
    return lambda x:b(x)-a(x)
def rates(a,b,J,T):
    h,k=a>T,b>T
    w=J[0]%2==1;z=J[1]%2==1
    d=dict(cut=T,fpr=h.mean(),power=k.mean(),balanced=.5*(1.-h.mean()+k.mean()))
    for p,q,m,n in [(w,z,h,k),(~w,~z,h,k)]:
        note='A' if p is w else 'noA'
        if p.sum()>500:d['fpr_'+note]=m[p].mean()
        if q.sum()>500:d['power_'+note]=n[q].mean()
    return d
def run_set(v,rep,n):
    assert 0<=rep<4
    rng=np.random.default_rng(710462+rep+35*sum(map(ord,v)))
    training=[paired(v,j,(rep,)) for j in (0,1)]
    test=[paired(v,j,(rep^1,)) for j in (0,1)]
    sample=[draw(t,rng,n) for t in test]
    negative=draw(training[0],rng,n)
    validation=[m[-1] for m in sample]
    out=[];check=[]
    for case,idx,err in scenarios:
        H=contrasts(np.array(idx),np.ones(len(idx)))
        for sd in scales:
            C=[covariance_total(data,H,err,sd) for data in training]
            x=trial(negative,H,err,sd)
            mean,cov=C[0]
            z=(x-mean)@np.linalg.inv(np.linalg.cholesky(cov)).T
            dm=max(abs(z.mean(0)));dv=np.max(abs(z.T@z/n-np.eye(z.shape[1])))
            check.append((dm,dv))
            assert dm<.12 and dv<.36
            trialset=[trial(m,H,err,sd) for m in sample]
            for how in ['RV','sky','joint','radius']:
                score0=classifier(C,how)
                train=score0(x);a,b=map(score0,trialset)
                order=np.argsort(train)
                for target in [0.,.01,.05]:
                    if target==0. and how=='radius':continue
                    cut=np.sort(train)[int((1.-target)*n)] if target else 0.
                    out.append(dict(data=v,rep=rep,test=rep^1,n=n,case=case,formal=err,sd=sd,method=how,
                      level=target,anchor_E=mean[-2],anchor_N=mean[-1],check_mean=dm,check_cov=dv,
                      **rates(a,b,validation,cut)))
    print(v,rep,n,len(out),np.max(check,axis=0),flush=True)
    with (D/('forecast_cut_%s_%d.csv'%(v,rep))).open('w',newline='') as f:
        w=csv.DictWriter(f,list(out[0]));w.writeheader();w.writerows(out)
if __name__=='__main__':run_set(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
