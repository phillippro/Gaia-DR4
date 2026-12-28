"""Conservative cross-check of the visit-block bootstrap and injection experiment."""
from census import *
from scipy.stats import beta
def fdr(vals):
    p=np.asarray(vals);o=np.argsort(p)
    q=p[o]*len(p)/np.arange(1,len(p)+1)
    return np.clip(np.minimum.accumulate(q[::-1])[::-1][np.argsort(o)],0,1)
def verify_scan(st,x,d,j):
    o=system(st,x)
    z=o['z'];n=len(z);r=len(o['per']);a=len(o['q'][0])
    val,k,acc=[v[0] for v in power(o,z)]
    v2=power(o,z,True)[0][0]
    assert abs(val-float(d['score']))<1e-6
    # Bonferroni correction across all frequencies for an additional white-noise gate.
    pb=lambda t,b,m:min(1.,beta.sf(t,2,(n-a-b-4)*.5)*m)
    p=max(float(d['search_p']),pb(val,0,r))
    pac=max(float(d['acc_p']),beta.sf(acc,1,(n-a-2)*.5))
    p2=max(float(d['beyond_acc_p']),pb(v2,2,r))
    crit=max(float(d['crit']),beta.isf(.01/r,2,(n-a-4)*.5))
    # If a clear signal is present, resample after taking out this best template.
    B=o['Q'][k]
    resid=project(B,z) if p<=.01 else z
    rng=np.random.default_rng(SEED+7000+j)
    ii,eff=injections(o,st,rng,crit,resid)
    # Test threshold portability in fresh white and positively correlated simulations.
    ids=o['ids'];noise=rng.normal(size=(n,512)); common=rng.normal(size=(ids.max()+1,512))[ids]
    white=power(o,noise)[0];mixed=power(o,np.sqrt(.75)*noise+.5*common)[0]
    # Additional stress test requiring consistency across time blocks.
    halves=[]
    for t0 in range(5):
        v=system(st,x[~((x[:,0]>=-3.25+t0*1.13)&(x[:,0]<-3.25+(t0+1)*1.13))])
        if v is None:continue
        power1,ki,_=power(v,v['z'])
        halves.append((power1[0],v['per'][ki[0]]))
    pgrid=np.array([h[1] for h in halves])
    f=float(d['period_yr'])
    fraction=np.mean(abs(np.log(pgrid/f))<=np.log(1.25))
    m=float(d['circ_scale_mj'])
    return dict(**st,**{k:float(d[k]) for k in list(d)[list(d).index('N'):list(d).index('eff5')]},
          p_joint=p,p_slow=pac,p_curved=p2,threshold=crit,screen=int(p<=.01),
          periodic_over_acc=int(p<=.01 and p2<=.01),annual_warning=int(.85<=f<=1.15),
          blended_warning=int(float(d['flagged_fraction'])>.1 or float(d['ipd_multi'])>5),
          endpoint_warning=int(f>=9.999 or f<=.601),
          stability25=fraction,noise_white=np.mean(white>crit),noise_correlated=np.mean(mixed>crit),
          **eff),ii
def main():
    rows=csvread(R/'census.csv');stars=samples();data=epochs();start=time.time()
    assert len(rows)==len(stars)
    res=[];tr=[]
    for j,(s,d) in enumerate(zip(stars,rows)):
        assert s['source_id']==d['source_id']
        info,sens=verify_scan(s,data[s['source_id']],d,j)
        res.append(info);tr+=sens
        if j%50==0 or info['screen']:print(j,s['host'],round(info['p_joint'],6),round(info['p_curved'],5),round(time.time()-start,1),flush=True)
    for r,q in zip(res,fdr([a['p_joint'] for a in res])):r['BH_q']=q
    write(R/'all_hosts.csv',res);write(R/'injection_recovery.csv',tr)
    write(R/'motion_flags.csv',[r for r in res if r['screen']])
if __name__=='__main__':main()
