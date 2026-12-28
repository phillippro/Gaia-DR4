"""Re-characterize the four listed cold orbits with a secure second RV record.

The primary survey still sets membership and exposure. Use the second RV
record for a sensitivity check and preserve the original event likelihood.
"""
from second_survey import pairs,both
from rvfit import Fit,Store,model
from posteriors import Direct,save_draws,systematic,NDRAW
from inclinations import derive,stats,phase_draws,grid
from shared import *
import time

class Joined:
    def __init__(self,store,star,rv):
        self.rows=store.rows
        self.cal=store.cal
        self.gaia=store.gaia
        self.star=star
        self.vel=rv
    def rvdata(self,i):
        assert i==self.star
        return self.vel

def fit_pair(store,i,j,anchors):
    a,b,v=both(store,i,j)
    u=store.cal[i]
    host=u['host']
    init=anchors[host]
    floors=[float(store.cal[t]['jitter']) for t in (i,j)]
    err=v['err'].copy()
    pri=np.arange(len(err))<len(a['y'])
    # Use the primary and additional scatter separately, and a shared residual floor.
    first=Fit(v,init,np.where(pri,floors[0],floors[1])).solve()
    est=[]
    for part in [pri,~pri]:
        scale=mad(first.res[part])*np.sqrt(np.sum(part)/max(1,np.sum(part)-2))
        est.append(np.sqrt(max(1.4**2,scale**2-np.median(err[part]**2))))
    v['err']=np.sqrt(err**2+np.maximum(0.,np.where(pri,*est)**2-1.4**2))
    fit=Fit(v,init,1.4).solve()
    rows=fit.report(dict(u,ninst=len(set(v['ch'])),primary=u['primary']+'+CLS'))
    for r in rows:
        r['first_noise']=np.hypot(np.sqrt(max(0.,est[0]**2-1.4**2)),fit.jitter)
        r['second_noise']=np.hypot(np.sqrt(max(0.,est[1]**2-1.4**2)),fit.jitter)
    raw={str(i)+'_'+k:getattr(fit,k) for k in ('x','s','cov')}
    return Joined(store,i,v),rows,raw

def run():
    st=Store();start=time.monotonic()
    anchors=groups(read(D/'anchors.csv'),'host')
    cat=by(read(R/'masses.csv'),'planet')
    marks=load(R/'mass_samples.npz')
    original=by(read(R/'rv_modes.csv'),'planet')
    all_rv=[];results=[];samples=[];saved=[];checks=[]
    for i,j in pairs(st):
        host=st.rows[i]['host']
        if host not in anchors:continue
        joined,rows,raw=fit_pair(st,i,j,anchors)
        all_rv.extend(rows)
        for row in rows:
            if row['role']!='plot':continue
            key=row['planet']
            o=original[key]
            result=dict(host=host,planet=key,dr4=st.rows[i]['dr4'],n0=o['n'],n=row['n'],p0=o['p'],dp0=o['dp'],
                p=row['p'],dp=row['dp'],e=row['e'],K=row['K'],before=o['flag'],after=row['flag'],
                first_method=cat[key]['method'],first_q50=cat[key]['q50'],usable=0)
            results.append(result)
            print(host,key,row['flag'],round(row['p'],2),round(row['dp'],2),flush=True)
            if not row['usable']:continue
            gen=rng('multi-survey',key)
            v=phase_draws(row,raw,128)
            kin,diag=grid(v,st.gaia(i),row,rows,gen,ncos=224,nnode=128)
            if kin is None:continue
            primary=derive(kin,float(st.rows[i]['msun'])*(1.+.05*gen.normal(size=NDRAW)))
            result.update(grid_q50=np.median(primary[1]),grid_support=diag['rv_ess'],log_relative=diag['log_relative'],
                        sky_best_red=diag['best_red'],grid_tail=diag['tail'])
            # The new grid only seeds the nonlinear calculation. No old posterior enters the density.
            marks['unfiltered'][int(cat[key]['key'])]=primary
            test=Direct(joined,{host:rows},raw,anchors,host,cat,marks,orbit=key)
            opt=test.optimum()
            draws=[];trials=[]
            for seed in (11,19):
                info,_=test.recover(seed,N=6144)
                trials.append(info)
                checks.append(info)
                x,m,plx,w=test.draws
                draws.append(save_draws(x,m,plx,test.t0,systematic(w,gen,NDRAW//2)))
            comb=np.hstack(draws)
            metrics=stats(comb[:11])
            ess=min(t['ess'] for t in trials)
            mw=max(t['maximum_weight'] for t in trials)
            diff=abs(trials[0]['q50']-trials[1]['q50'])/metrics['q50']
            good=ess>=250 and mw<.035 and diff<.03 and diag['best_red']<=3. and diag['log_relative']>=-5. and diag['tail']<=.30 and diag['rv_ess']>=5.12
            result.update(**metrics,agreement=diff,min_ess=ess,max_weight=mw,usable=int(good))
            print('two inputs',round(metrics['q50'],3),round(ess),round(mw,4),round(diff,3),good,flush=True)
            if good:
                samples.append(comb)
                saved.append(key)
    assert len(results)==4
    save(R/'second_modes.csv',all_rv)
    save(R/'second_orbits.csv',results)
    save(R/'second_checks.csv',checks)
    np.savez_compressed(R/'second_orbits.npz',samples=np.asarray(samples,dtype='f4').reshape(-1,12,NDRAW),
           planet=np.array(saved,dtype='U40'),fields=np.r_[marks['fields'].astype('U12'),np.array(['parallax'])])
    print('second RV checks',saved,round(time.monotonic()-start,1),flush=True)

def test_population():
    from updates import assess
    a=load(R/'second_orbits.npz')
    extra=dict(zip(a['planet'],a['samples']))
    unmatched={v['host'] for v in read(D/'rv_stars.csv') if v['main']=='1' and not v['dr4']}
    assert len(unmatched)==15
    # Omitting all ambiguous targets also removes their RV exposure from the denominator.
    assess([('baseline',{}),('two_surveys',dict(external=extra)),('remove_15',dict(omit=unmatched)),
        ('both_changes',dict(external=extra,omit=unmatched))],R/'second_influence.csv')

if __name__=='__main__':
    import sys
    if 'influence' not in sys.argv:run()
    test_population()
