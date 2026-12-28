"""Calibrate a third gate with shared within-visit-group noise. Test on fresh draws."""
from census import *
from calibrate import fdr
def run(st,d,o,rng):
    t=o['t'];z=o['z'];ids=o['ids']
    def sim(n,rho):
        return np.sqrt(1-rho)*rng.normal(size=(len(z),n))+np.sqrt(rho)*rng.normal(size=(ids[-1]+1,n))[ids]
    null=sim(2999,.25)
    b,_,_=power(o,null)
    b2,_,_=power(o,null,True)
    c=max(float(d['threshold']),np.sort(b)[-30])
    p=max(float(d['p_joint']),pvalue(float(d['score']),b))
    p2=max(float(d['p_curved']),pvalue(float(d['beyond_acc_score']),b2))
    r=dict(d)
    r['two_gate_screen']=int(d['screen']);r['two_gate_eff5']=float(d['eff5'])
    v,k,_=power(o,z);v=v[0];assert (v>c)==(p<=.01)
    sc=p<=.01
    resid=project(o['Q'][k[0]],z) if sc else z
    for rho in (0,.25,.5):
        v0=power(o,sim(512,rho))[0]
        r['test_'+str(int(100*rho))]=float((v0>c).mean())
    pairs=(ids[1:]==ids[:-1])
    r['pairs']=int(pairs.sum())
    r['pair_cosine']=np.dot(resid[1:][pairs],resid[:-1][pairs])/np.sqrt(np.sum(resid[1:][pairs]**2)*np.sum(resid[:-1][pairs]**2)) if pairs.any() else np.nan
    draws,eff=injections(o,st,rng,c,resid)
    for key in ('noise_white','noise_correlated','BH_q','threshold','p_joint','p_curved','periodic_over_acc','screen'):r.pop(key)
    r.update(**eff,critical_score=c,p_motion=p,p_after_acc=p2,flag=int(sc),nonannual=int(sc and not int(d['annual_warning'])),curved=int(sc and p2<=.01))
    if r['host']=='TOI-4504':
        r.update(lambda_deg='',err_deg='',prob_abs_lambda_gt30='',angle_ref='Orbital parameter only. Excluded.')
    return r,draws
if __name__=='__main__':
    stars=samples();data=epochs();rows=[];draws=[];start=time.time()
    for j,(s,d) in enumerate(zip(stars,csvread(R/'all_hosts.csv'))):
        assert d['source_id']==s['source_id']
        o=system(s,data[s['source_id']])
        r,n=run(s,d,o,np.random.default_rng(SEED+14000+j))
        rows.append(r);draws+=n
        if j%50==0 or r['flag']:print(j,s['host'],r['p_motion'],r['nonannual'],r['curved'],round(time.time()-start,1),flush=True)
    assert len(rows)==303
    for r,v in zip(rows,fdr([d['p_motion'] for d in rows])):r['motion_bh_q']=v
    write(R/'gaia_hosts.csv',rows);write(R/'sensitivity.csv',draws)
