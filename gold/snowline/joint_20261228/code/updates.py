"""Audit every membership choice and propagate alternate local posterior or recovery estimates."""
from likelihood import *
from collections import Counter

def archive():
    survey,ma,raw,sim,lim=rbase()
    val=rdata(draws=128,blocks=1)
    records=[]
    for j,r in enumerate(ma):
        star=survey[int(r['star'])]
        key=r['planet'];u=raw['adopted'][j]
        p,q,a,m,e,minimum=np.median(u[:6],axis=1)
        keep=key in val.keys
        reason=[]
        if r['role']!='plot':reason.append('outside_figure')
        if float(star['msun'])<.6 or float(star['msun'])>1.4:reason.append('host_mass')
        if not (1<=a<10.):reason.append('radius')
        if not (.30<=minimum<20.):reason.append('minimum_mass')
        if e>=.90:reason.append('eccentricity')
        if q>=40:reason.append('latent_mass')
        assert keep==(not reason)
        records.append(dict(host=r['host'],planet=key,primary=r['survey'],dr4=star['dr4'],nominal_stellar_mass=star['msun'],
              retained=int(keep),reason='|'.join(reason) or 'included',method=r['method'],role=r['role'],snapshot=r['snapshot'],
              plot_mass=r['plotted_mj'],plot_type=r['kind'],period=p,axis=a,e=e,minimum=minimum,q16=r['q16'],q50=q,q84=r['q84'],
              prob_jupiter=r['jupiter'],prob_heavy=r['heavy'],prob_20plus=r['over20'],prob_in_window=r['in_band']))
    save(R/'membership.csv',records)
    print('membership',Counter(v['reason'] for v in records),flush=True)
    print('retained orbits',Counter(v['method'] for v in records if v['retained']),flush=True)
    print('total posterior contributions',[(k,round(sum(float(r[k]) for r in records if r['retained']),2)) for k in
                               ['prob_jupiter','prob_heavy','prob_20plus','prob_in_window']],flush=True)
    # Quantify angular-grid changes. Compare medians as a numerical check, without counting extra systems.
    orig=by(ma,'planet')
    lines=[]
    for r in read(R/'angular_check/masses.csv'):
        b=orig[r['planet']]
        lines.append(dict(planet=r['planet'],host=r['host'],main=b['raw_q50'],fine=r['raw_q50'],
                      ratio=number(r['raw_q50'])/number(b['raw_q50']),main_flag=b['ast_flag'],fine_flag=r['ast_flag'],
                      method=b['method'],refined_method=r['method'],low_support=int(number(r.get('rv_ess'))<6)))
    save(R/'resolution.csv',lines)

def assess(experiments,out):
    ga=Likelihood(gdata(draws=192))
    m=[]
    for tag,config in experiments:
        rd=rdata(blocks=1,draws=192,**config)
        model=Likelihood(rd)
        print(tag,len(rd.keys),'events',flush=True)
        for name,band in [('fixed','planet'),('small_grains','planet'),('early','planet'),('fixed','heavy'),('fixed','jupiter')]:
            j=Joint(*( [model] if band=='jupiter' else [ga,model] )).template(name,band)
            # These are fixed-amplitude sensitivity tests with nuisance parameters profiled out.
            val=j.delta(1.)
            rec=dict(scenario=tag,model=name,band=band,summary=j.label,targets=rd.nstars,nrv=model.n,hosts=len(set(rd.event.host)),
                      rv_slope=Joint(model).slope(0.),rv_doubling=Joint(model).delta(1.),combined_slope=j.slope(0.),
                      doubling=val,selection_nodes=len(rd.selection),nreplaced=len(set(config.get('external',{}))&set(rd.keys)))
            if name=='fixed' and band=='planet':print('change',round(val,3),flush=True)
            m.append(rec)
        save(out,m)

def alternate():
    sampled=read(R/'nonlinear.csv')
    assert len(sampled)==104
    ex=load(R/'nonlinear.npz')
    direct=dict(zip(ex['planet'],ex['samples']))
    check=by(read(R/'masses.csv'),'planet')
    norm={k:v for k,v in direct.items() if check[k]['ast_flag']=='pass'}
    expanded=norm.copy()
    for k,v in direct.items():
        if check[k]['ast_flag']=='orbit_support':expanded[k]=v
    assert min(arr(read(R/'chain_mix_HD221287.csv'),'pass_check'))==1.
    for src in ['two_orbits','chain_mix_HD221287']:
        tmp=load(R/(src+'.npz'))
        for k,v in zip(tmp['planet'],tmp['samples']):
            if k in check:expanded[k]=v
    keep={k:v for k,v in expanded.items() if k not in norm}
    print('extra',list(keep),flush=True)
    cfg=[('standard',{}),('high_support',dict(external=norm)),('expanded',dict(external=expanded)),
         ('new_membership',dict(external=expanded,reselect=True)),('special',dict(external=keep))]
    assess(cfg,R/'posterior_sensitivity.csv')

def intact():
    # Replace the response only to assess model sensitivity. A peak in an intact record can belong to an existing companion.
    # Also ask for a matched period in the real data, leaving the same targets in the denominator.
    real=read(R/'search_observed_primary.csv')
    corr=by(read(R/'correlated_calibration.csv'),'channel')
    ex=[('independent_signal',{})]
    for c in ['rv','joint']:
        lim=float(corr[c]['threshold'])
        w={r['planet'] for r in real if r['role']=='plot' and number(r[c+'_stat'])>lim and
              abs(number(r[c+'_p'])/float(r['reference'])-1.)<=.05}
        for mod in [False,True]:
            label=('intact_' if mod else 'corr_')+c+'_05'
            opts=dict(correlated=True,intact=mod,response=c+'_05')
            ex.append((label,opts))
            ex.append((label+'_matched',dict(restrict=w,**opts)))
    assess(ex,R/'intact_sensitivity.csv')
if __name__=='__main__':
    import sys
    for job in sys.argv[1:] or ['archive','alternate','intact']:dict(archive=archive,alternate=alternate,intact=intact)[job]()
