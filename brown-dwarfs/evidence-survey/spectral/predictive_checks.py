"""Compare the discrimination power of a dated, withheld set of CRIRES+ spectra.

These are simulations conditional on forecast precision. Alternate replicas
fit the predictive density and generate the independent simulated test data.
"""
from score_correlated import *
from disjoint import save
from scipy.stats import rankdata
def generate(model,n,rng):
    m,C,w=model
    ids=rng.choice(len(m),p=np.exp(w),size=n)
    t=np.einsum('nij,nj->ni',np.linalg.cholesky(C[ids]),rng.normal(size=(n,m.shape[1])))
    return m[ids]+t
def quant(x,w):
    i=x.argsort()
    return np.interp([.05,.16,.50,.84,.95],np.cumsum(w[i])-.5*w[i],x[i])
def intervals(v,seed):
    rng=np.random.default_rng(seed)
    out=[];n=16384
    for B in range(2):
        a=bundles(v,B)
        # The release-window comparison is differential. Each visit has an
        # assumed 35 m/s formal error and all visits share one free intercept.
        m=a['mean'];orb=a['orbit'];w=np.exp(a['lw'])
        H=np.eye(6)
        y=generate(observed(a,H,np.full(6,35.**2)),n,rng)
        for i,j in [(i,0) for i in range(1,6)]+[(4,1),(4,3),(5,1)]:
            d=dict(data=v,B=B,first=dates()[j],second=dates()[i],formal=35.)
            for key,r,s in [('orbit',orb[:,i]-orb[:,j],w),('process',m[:,i]-m[:,j],w),('observed',y[:,i]-y[:,j],np.full(n,1./n))]:
                for label,q in zip(('05','16','50','84','95'),quant(r,s)):d[key+label]=q
                d[key+'_positive']=s@(r>0.)
            out.append(d)
    save('predicted_contrasts_'+v+'.csv',out)
def validate(v,seed,n=1024):
    out=[]
    for rep in range(2):
        model=[bundles(v,B,(rep,rep+2)) for B in (0,1)]
        test=[bundles(v,B,(1-rep,3-rep)) for B in (0,1)]
        for j,(l,ids,sigma,groups) in enumerate([
             ('first2',[0,1],35,[0,0]),('march_may',[1,4],35,[0,0]),('first5',list(range(5)),35,[0]*5),
             ('all35',list(range(6)),35,[0]*6),('all70',list(range(6)),70,[0]*6),
             ('all100',list(range(6)),100,[0]*6),('groups',list(range(6)),35,[0,1,1,2,2,2]),
             ('first2vs4',[0,1,2,3,4,5],35,[0,0,1,1,1,1])]):
            rng=np.random.default_rng(seed+rep*100+j)
            H=contrasts(np.array(ids),np.array(groups))
            obs=lambda p:observed(p,H,np.full(6,float(sigma)**2))
            y=np.concatenate([generate(obs(u),n,rng) for u in test])
            z,a=[score(y,obs(p)) for p in model]
            d=a[:,0]-z[:,0]
            spec=(d[:n]<0.).mean();sens=(d[n:]>0.).mean()
            auc=(rankdata(d)[n:].mean()-(n+1.)/2.)/n
            s=a[n:,1];t=z[:n,1]
            out.append(dict(data=v,fold=rep,case=l,formal=sigma,rank=len(H),n_class=n,
                       specificity=spec,sensitivity=sens,balanced=.5*(spec+sens),AUC=auc,
                       null_logfactor=np.median(d[:n]),B_logfactor=np.median(d[n:]),
                       new_B_gt10=(d[n:]>np.log(10.)).mean(),wrong_B_gt10=(d[:n]>np.log(10.)).mean(),
                       mc_se=.5*np.sqrt((spec*(1.-spec)+sens*(1.-sens))/n),
                       low_supp_true=np.mean(np.r_[s,t]<100.)))
            print(v,rep,l,round(auc,4),round(.5*(spec+sens),4),flush=True)
    save('prediction_power_'+v+'.csv',out)
if __name__=='__main__':
    if sys.argv[1]=='test':checks()
    else:
        v=sys.argv[1];seed=318764+sum(map(ord,v))
        intervals(v,seed);validate(v,seed+51379)

