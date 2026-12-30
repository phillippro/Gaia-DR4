"""Display values from the independently checked, conditional orbit screens."""
from evidence import *
from observations import compact
periods=[100.,171.4,500.,600.,800.]
def physics(k,p):
    return one('host_continuous',task=k,period=float(p))
def peaks(k,model='same'):
    return one('host_peaks',task=k,model=model)
def windows(k,p='band',m=.4,season=0):
    return {r['plan']:r for r in get('sum14_calendar_summary',hd=k,period=p,mass=m,alternate=0,season=season)}
def data():
    control={}
    for p in periods:
        control[str(p)]=[compact(physics(k,p),'achieved upper cap control free_hi angular period_lower mass_a')
                         for k in (7,15,20,21,22,23,24)]
    eps={}
    for r in load('host_indi'):
        pair=eps.setdefault(r['case'],{}).setdefault(r['period'],{})
        pair[r['host']]=compact(r,'absent same union_mj worst')
    scans={}
    for r in load('host_peaks'):
        q=scans.setdefault(r['task'],dict(system=r['system']))
        q[r['model']]=compact(r,'free_period free_mass unrestricted_p cap peak mass gain noise_p A_tail at_free')
    sched={};dates={}
    for r in load('sum14_calendar_summary'):
        if r['alternate']!='0':continue
        key='_'.join(r[k]for k in ('hd','mass','period','season'))
        w=sched.setdefault(key,{})
        w[r['plan']]=compact(r,'eligible min_valid flag right flag14 right14 stellar stellar14 min_pair change_min change_max alias harmonic')
    for src in ('inputs/sum_dates.csv','inputs/sum_extended.csv'):
        for r in load(src):
            if r['program']in ('mix3','mix4','span3','span4','three'):
                dates.setdefault(r['hd']+'_'+r['program'],[]).append(r['utc'][:10])
    assert len(scans)==16 and len(sched)==448 and len(dates)==70
    assert all(len(v)==16 for v in dates.values())
    assert len(eps)==10 and all(len(v)==19 for v in eps.values())
    examples={}
    for r in load('example_span'):
        j=r['job']
        if j=='0':continue
        q=one('example_costs',job=j)
        orb=one('host_examples',job=j)
        examples[j]=dict(cost=compact(q,'images absolute velocity mass spectrum total GaiaAL Hip'),
                orbit=compact(orb,'mass_a P_A ecc_b phase_b sign'),
                duration=compact(r,'years tight_yr min_peri retained clear_001'),
                state=[r['event'],r['tight_event']])
    diffs={};sensitivity={}
    for r in load('contrast_calendar_summary'):
        if r['alternate']!='0':continue
        key='_'.join(r[k]for k in ('mass','period','season'))
        diffs.setdefault(key,{})[r['plan']]=compact(r,'eligible min_valid flag right flag14 right14 stellar stellar14 min_pair')
    for p in ('three','mix3','mix4','span3','span4'):
        for name in ('B','B-c'):
            tests=get('contrast_sensitivity',mode=name,plan=p)
            assert len(tests)==3
            sensitivity.setdefault(p,{})[name]=[min(f(v,k) for v in tests)for k in 'sd90 p_10 p_20 p_30 p_50 p_75 p_100 p_150'.split()]
    assert len(examples)==10 and len(diffs)==32
    velocity={}
    for name in ('first','second','shared','split'):
        v=one('rv_short_designs',name=name)
        blocks=velocity[name]=dict(weights=[(r['utc'][:19].replace('T',' '),f(r,'coefficient'))for r in get('rv_short_dates',name=name)],
                     score=compact(v,'lo hi case21 case24 case47 case49'),rows={})
        for r in get('rv_short_power',name=name):
            sd=r['sigma']
            blocks['rows'][sd]=compact(r,'sd L U test least best extra_offset')+[
              f(one('rv_short_orientation',name=name,sigma=sd,e=e),'isotropic')for e in (0.,.4,.75,.78,.8)]
        assert len(blocks['rows'])==9
    bias={}
    for r in get('rv_short_precision'):
        key=r['bias']
        grid={v['sigma']:compact(v,'raw_test raw_least L U protected_test protected_least')
              for v in get('rv_short_bias',bias=key)}
        assert len(grid)==4
        bias[key]=dict(error=f(r,'sigma90'),grid=grid)
    assert len(bias)==8
    return dict(control=control,eps=eps,scans=scans,sched=sched,dates=dates,examples=examples,diffs=diffs,sensitivity=sensitivity,velocity=velocity,bias=bias)

