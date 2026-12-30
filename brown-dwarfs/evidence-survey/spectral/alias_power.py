"""How well do the pending spectra distinguish two surviving periods?

Keep one free RV zero per new series. Cross-validate a fully marginalized
one-dimensional likelihood for every pair, using normal CDF differences
rather than density estimates at simulated points. Predictions must use
the *same* calibration at both ends of a contrast.
"""
from score_correlated import *
from scipy.special import ndtr
from itertools import combinations
def histogram(m,v,w,x):
    c=np.zeros(len(x))
    for s in range(0,len(w),160):
        a=slice(s,s+160);b=(x[None]-m[a,None])/np.sqrt(v[a,None])
        c+=w[a]@ndtr(b)
    np.clip(c,0.,1.,out=c)
    bins=np.diff(np.r_[0.,c,1.])
    assert min(bins)>-1.e-9 and abs(bins.sum()-1)<1.e-9
    return np.maximum(0.,bins)
def tabulate(q,i,j,sigma,grid):
    ret={}
    for k,a in q.items():
        w=np.exp(a['lw'])
        p=a['P'];C=a['cov'];m=a['mean'][:,j]-a['mean'][:,i]
        v=C[:,j,j]+C[:,i,i]-2*C[:,i,j]+2*sigma**2
        assert min(v)>=2*sigma**2-1.e-5 and abs(w.sum()-1.)<1.e-8
        if k==0:masks=[('zero',p==p)]
        else:masks=[('peak',(p>150.)&(p<200.)),('alias',(p>104.)&(p<123.))]
        for label,r in masks:
            if not np.any(r):continue
            s=w[r].sum();x=w[r]/s
            u=histogram(m[r],v[r],x,grid)
            ret[label]=dict(a=u,cdf=np.cumsum(u)[:-1],n=np.sum(r),ess=1./(x@x),total=s)
    return ret
def compare(u,v,which,grid):
    h,g=which
    a,b=u[h]['a'],u[g]['a']
    comp=a>=b
    # The cut is calculated using training draws only.
    X,Y=v[h]['a'],v[g]['a']
    spec=Y[~comp].sum();sens=X[comp].sum()
    pooled1,pooled0=.5*(X+a),.5*(Y+b)
    return dict(balanced=.5*(spec+sens),specificity=spec,sensitivity=sens,
         agree=.5+.25*abs(pooled1-pooled0).sum(),
         resolution_error=.25*(abs(pooled1-pooled0).sum()-abs((pooled1-pooled0).reshape(-1,2).sum(axis=1)).sum()),
         power10=X[a>10.*b].sum(),wrong10=Y[a>10.*b].sum(),total_X=u[h]['total'],total_Y=u[g]['total'],
         ess_X=u[h]['ess'],ess_Y=u[g]['ess'])
def main(v):
    grid=np.arange(-3500.,3500.1,5.)
    dates0=dates();rows=[]
    packs=[{B:bundles(v,B,(t,t+2)) for B in [0,1]} for t in (0,1)]
    for i,j in combinations(range(6),2):
        for sigma in [35.,75.]:
            a,b=[tabulate(q,i,j,sigma,grid) for q in packs]
            for x,y in [('peak','alias'),('peak','zero'),('alias','zero')]:
                if not all(z in pack for pack in [a,b] for z in [x,y]):continue
                out=dict(data=v,first=dates0[i],last=dates0[j],err=sigma,numerator=x,denominator=y)
                for h in [x,y]:
                    # Predictive quantiles are pooled by conditional weight in
                    # each fold. Threshold scores are always out-of-fold.
                    l,r=[pack[h] for pack in (a,b)]
                    weight=np.array([l['total']*np.exp(packs[0][int(h!='zero')]['Z']-packs[1][int(h!='zero')]['Z']),r['total']])
                    c=np.average([l['cdf'],r['cdf']],weights=weight,axis=0)
                    p=np.interp([.05,.16,.5,.84,.95],c,grid)
                    out.update({h+t:d for t,d in zip(('05','16','50','84','95'),p)})
                    out[h+'_positive']=1.-c[len(c)//2]
                for split,(z,w) in enumerate(((a,b),(b,a))):
                    rows.append(dict(**out,fold=split,**compare(z,w,(x,y),grid)))
    with (D/('alias_power_'+v+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
    print(v,len(rows),max(r['resolution_error'] for r in rows),flush=True)
if __name__=='__main__':main(sys.argv[1])
