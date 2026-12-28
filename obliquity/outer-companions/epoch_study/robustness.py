"""Check already flagged stars against a higher correlation null and refit selected examples."""
from census import *
from orbits import fit
def main():
    a=csvread(R/'gaia_hosts.csv')
    data=epochs();stars=samples();out=[];jk=[]
    d={s['host']:s for s in csvread(R/'motion_flags.csv')}
    for j,(st,r) in enumerate(zip(stars,a)):
        if int(r['flag'])==0:continue
        x=data[st['source_id']]
        o=system(st,x);ids=o['ids'];n=len(ids)
        rng=np.random.default_rng(SEED+22000+j)
        sim=(rng.standard_normal((n,9999))+rng.standard_normal((ids[-1]+1,9999))[ids])/np.sqrt(2)
        val=power(o,sim)[0]
        p=max(float(r['p_motion']),pvalue(float(r['score']),val))
        out.append(dict(host=st['host'],source_id=st['source_id'],p_with_half_shared=p,passes=int(p<=.01),
                        nonannual_strict=int(p<=.01 and int(r['nonannual']))))
        print(st['host'],round(p,4),flush=True)
    write(R/'noise_check.csv',out)
    for j,st in enumerate(stars):
        h=st['host']
        if h not in ['TOI-1130','HD 39091','TOI-677']:continue
        x=data[st['source_id']]
        block=np.minimum(4,np.floor(5*(x[:,0]-x[:,0].min())/np.ptp(x[:,0])).astype(int))
        for i in range(5):
            if not np.any(block==i):continue
            xx=x[block!=i]
            obj=system(st,xx)
            v,k,_=power(obj,obj['z'])
            dd=dict(d[h],score=v[0],period_yr=obj['per'][k[0]])
            f=fit(st,xx,dd)
            jk.append(dict(host=h,omit_block=i+1,n_omitted=int(sum(block==i)),**{k:f[k] for k in
              ['P_yr','ecc','dark_Mj','folded_i_deg','P_yr_min','P_yr_max','rss_fraction']}))
            print(h,i+1,*(round(f[k],3)for k in ['P_yr','ecc','dark_Mj','folded_i_deg']),flush=True)
    write(R/'window_check.csv',jk)
if __name__=='__main__':main()
