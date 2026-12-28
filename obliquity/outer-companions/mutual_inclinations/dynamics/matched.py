"""Paired host results and selection sensitivity, prior grid and independent check."""
from physics import *
from conditional import limit

def run():
    A=by(HERE/'host_limits.csv'); V=by(HERE/'host_environment.csv'); G=by(EPOCH/'gaia_hosts.csv')
    C=read(HERE/'cone_hosts.csv')
    X=read(HERE/'continuous_hosts.csv')
    grids={k:{r['host']:r for r in C if r['scenario']==k} for k in ['cone','subjovian']}
    continuous={k:{r['host']:r for r in X if r['window']=='short' and r['model']=='reference' and r['mass_grid_mj']==k} for k in ['1-10','0.1-0.55']}
    b=[]
    for h,r in grids['cone'].items():
        a=A[h];v=V[h];g=G[h];z=grids['subjovian'][h]
        clean=int(v['Nstar'])==1 and v['n_loose']=='0' and v['close_bright']=='0'
        ess=min(num(r['effective_orbits']),num(z['effective_orbits']))
        def value(k,t):
            return num(continuous[k][h][t]) if h in continuous[k] else np.nan
        b.append(dict(host=h,inner=a['planet'],gaia_dr4_source_id=a['source_id'],abs_lambda=num(a['abs_lambda']),
                   err_lambda=num(a['lambda_error']),mass_inner_mj=num(a['mass_inner_mj']),dist_pc=num(g['dist_pc']),
                   motion_flag=int(a['motion_flag']),Nstar=int(v['Nstar']),Nplan=int(g['Nplan']),other_close=a['other_close'],
                   near_source_or_loose=int(int(v['n_loose'])>0 or int(v['close_bright'])>0),
                   visually_single=int(clean),no_known_extra=int(clean and int(g['Nplan'])==1),
                   min_effective=ess,primary=int(ess>=32),grid_giant=num(r['efficiency']),grid_small=num(z['efficiency']),
                   log_giant=value('1-10','efficiency'),log_small=value('0.1-0.55','efficiency'),
                   log_giant_se=value('1-10','simulation_se'),log_small_se=value('0.1-0.55','simulation_se'),
                   log_giant_ess=value('1-10','ess'),log_small_ess=value('0.1-0.55','ess')))
    matched=[z for z in b if z['primary']]
    assert set(continuous['1-10'])==set(continuous['0.1-0.55'])=={z['host'] for z in matched}
    save('matched_hosts.csv',sorted(matched,key=lambda z:-z['log_giant']))
    sensitivity=[]
    for label,min_n,where in [
        ('all',32,lambda a:True),('omit_nearby',32,lambda a:a['host'] not in ['GJ 436','GJ 3090']),
        ('omit_known_multiple_stars_or_neighbors',32,lambda a:a['visually_single']),
        ('omit_close_planets_too',32,lambda a:a['visually_single'] and not a['other_close']),
        ('no_known_additional_object',32,lambda a:a['no_known_extra']),
        ('angle_minus_1sigma_gt30',32,lambda a:a['abs_lambda']-a['err_lambda']>30.),
        ('angle_minus_2sigma_gt30',32,lambda a:a['abs_lambda']-2*a['err_lambda']>30.),
        ('precise_15',32,lambda a:a['err_lambda']<=15.),
        ('min16',16,lambda a:True),('min64',64,lambda a:True)]:
        s=[a for a in b if a['min_effective']>=min_n and where(a)]
        obs=sum(a['motion_flag'] for a in s)
        for weights in ['grid','log']:
            if min_n<32 and weights=='log':continue
            v,w=[np.array([a[weights+'_'+tag] for a in s]) for tag in ('giant','small')]
            assert np.isfinite(v+w).all()
            rec=dict(selection=label,mass_prior=weights,n=len(s),observed=obs,expected_giant=v.sum(),
                   expected_small=w.sum(),conditional_upper_giant=limit(obs,v),conditional_upper_small=limit(obs,w),
                   hosts=' | '.join(a['host']for a in s))
            sensitivity.append(rec)
            print(label,weights,len(s),obs,round(v.sum(),3),round(w.sum(),3))
    save('matched_checks.csv',sensitivity)
if __name__=='__main__':run()
