"""Equal-class predictions for an observed companion in two period ranges.
The original occurrence test is separate. These classes share an orbital model.
"""
from alias_power import histogram,compare
from alias_bank import pack
from forecast_cut import *
from itertools import combinations
from noise_post import quantile
from disjoint import save
def period_draws(v,p,reps):
    a=pack(v,p,reps)
    assert len(a['lw'])==2304*len(reps)
    a['diff']=a['sky']
    return a
def marginal(h,i,j,sigma,grid):
    ret={}
    for label,a in h.items():
        w=np.exp(a['lw']);C=a['cov'];m=a['mean'][:,j]-a['mean'][:,i]
        v=C[:,j,j]+C[:,i,i]-2*C[:,i,j]+2*sigma**2
        assert min(v)>=2*sigma**2-1.e-5 and abs(w.sum()-1.)<1.e-8
        u=histogram(m,v,w,grid)
        ret[label]=dict(a=u,cdf=np.cumsum(u)[:-1],n=len(w),ess=1./(w@w),total=1.)
    return ret
def main(v):
    grid=np.arange(-3500.,3500.1,5.)
    q=('peak','alias')
    days=dates();rows=[]
    t=[{p:period_draws(v,p,(i,i+2)) for p in q} for i in (0,1)]
    for i,j in combinations(range(6),2):
        for sigma in [35.,75.]:
            a,b=[marginal(d,i,j,sigma,grid) for d in t]
            out=dict(data=v,first=days[i],last=days[j],err=sigma,numerator=q[0],denominator=q[1])
            for h in q:
                l,r=[d[h] for d in (a,b)]
                weight=np.array([np.exp(t[0][h]['Z']-t[1][h]['Z']),1.])
                c=np.average([l['cdf'],r['cdf']],weights=weight,axis=0)
                p=np.interp([.05,.16,.5,.84,.95],c,grid)
                out.update({h+s:d for s,d in zip(('05','16','50','84','95'),p)})
                out[h+'_positive']=1.-c[len(c)//2]
            for split,(z,w) in enumerate(((a,b),(b,a))):
                rows.append(dict(**out,fold=split,**compare(z,w,q,grid)))
    save('window_power_'+v+'.csv',rows)
    f=[];n=65536
    for split in [0,1]:
        rng=np.random.default_rng(682340+split+sum(map(ord,v)))
        train=[t[split][p] for p in reversed(q)]
        sample=[draw(t[1-split][p],rng,n) for p in reversed(q)]
        for err in [35.,75.]:
            for case,idx in [('March',[0,1]),('April',[0,1,2,3]),('May',[0,1,2,3,4]),
                    ('November',[0,1,2,3,4,5]),('sameOB',[3,4]),('peakPair',[1,5])]:
                H=contrasts(np.array(idx),np.ones(len(idx)))
                for sd in [.03,.1,.2]:
                    C=[covariance_total(a,H,err,sd) for a in train]
                    for how in ['RV','sky','joint']:
                        score=classifier(C,how)
                        x,y=[score(trial(u,H,err,sd)) for u in sample]
                        f.append(dict(data=v,case=case,err=err,sd=sd,n=n,method=how,fold=split,
                               specificity=(x<=0.).mean(),sensitivity=(y>0.).mean(),balanced=.5*((x<=0.).mean()+(y>0.).mean())))
    save('window_joint_'+v+'.csv',f)
    tab=[]
    for h in q:
        a=period_draws(v,h,(0,1,2,3));w=np.exp(a['lw']);R=a['diff']
        for key,x in dict(P=a['P'],K=a['K'],m=a['mass'],alpha=a['alpha'],dE=R[:,0],dN=R[:,1]).items():
            u=dict(data=v,region=h,item=key,logz=a['Z'],n=len(x))
            u.update({'q'+tag:z for tag,z in zip(['05','16','50','84','95'],quantile(x,w))})
            tab.append(u)
    save('window_fit_'+v+'.csv',tab)
    print(v,len(rows),len(f),len(tab))
if __name__=='__main__':main(sys.argv[1])
