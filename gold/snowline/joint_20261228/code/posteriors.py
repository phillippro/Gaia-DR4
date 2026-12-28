"""Independent nonlinear cross-checks. Weak coverage in a local importance fit never replaces the default grid."""
from direct import *
from inclinations import derive,stats,NDRAW
from argparse import ArgumentParser

def save_draws(theta,stellar,plx,t0,y):
    lp,lk,ec,es,l,u,node=theta[y].T
    w=np.arctan2(es,ec)
    phase=(l-w-C*t0/np.exp(lp))%C
    res=derive((np.exp(lp),np.exp(lk),np.hypot(ec,es),w%C,phase,np.tanh(u),node%C),stellar[y])
    return np.vstack([res,plx[y]])

def systematic(w,gen,n):
    return np.minimum(len(w)-1,np.searchsorted(np.cumsum(w)/w.sum(),(np.arange(n)+gen.random(n))/n))

def run():
    start=time.monotonic();st=Store()
    modes=groups(read(R/'rv_modes.csv'),'host');data=load(R/'rv_modes.npz')
    anchors=groups(read(D/'anchors.csv'),'host')
    grid=load(R/'mass_samples.npz');cat=by(read(R/'masses.csv'),'planet')
    # Validate every primary sample orbit with an acceptable local RV fit. Include one archive-only test.
    targets=[q for q in cat.values() if int(q['rv_ok']) and (q['role']=='plot' or q['host']=='HIP2247')]
    targets.sort(key=lambda v:(v['host'] not in BENCH+['HD111232','HD30177','HD66428','HD165131'],int(v['star'])))
    output=[];raw=[];valid=[]
    rows=[]
    for j,z in enumerate(targets):
        host=z['host'];key=z['planet'];g=rng('draws',key)
        obj=Direct(st,modes,data,anchors,host,cat,grid,orbit=key)
        opt=obj.optimum()
        assert np.isfinite(opt.cost)
        pair=[];draws=[]
        for seed in [11,19]:
            # A local Student proposal has low effective size for diffuse or multimodal angles.
            res,_=obj.recover(seed,6144 if j<14 else 3072)
            x,m,par,w=obj.draws
            draws.append(save_draws(x,m,par,obj.t0,systematic(w,g,NDRAW//2)))
            pair.append(res)
            raw.append(res)
        k=np.concatenate(draws,axis=1)
        q16,q,q84=np.quantile(k[1],[.16,.5,.84])
        diff=abs(pair[0]['q50']-pair[1]['q50'])
        lo=min(r['ess'] for r in pair)
        mx=max(r['maximum_weight'] for r in pair)
        ok=lo>=250 and mx<.035 and diff<.03*q
        row=dict(host=host,planet=key,role=z['role'],grid_quality=z['ast_flag'],grid_mass=z['raw_q50'],adopted=z['q50'],
                  rep1=pair[0]['q50'],rep2=pair[1]['q50'],min_ess=lo,max_weight=mx,repeated_difference=diff,
                  accepted=int(ok),q16=q16,q50=q,q84=q84,ratio_to_grid=q/float(z['raw_q50']),sky_red=pair[0]['sky_red50'])
        output.append(row)
        if ok:valid.append(key);rows.append(k)
        if j<14 or (j+1)%10==0 or j+1==len(targets):
            save(R/'nonlinear.csv',output)
            save(R/'nonlinear_repeats.csv',raw)
            np.savez_compressed(R/'nonlinear.npz',planet=np.array(valid),samples=np.array(rows).astype('f4'),
                             fields=np.r_[grid['fields'].astype('U12'),np.array(['parallax'])])
            print(j+1,'/',len(targets),host,round(q,2),round(lo,2),len(valid),'accepted',round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':run()
