"""Add B to independently fitted 0 and A posteriors. Diagnose the
ratios against both the old samples and the path through B first.
"""
from marginal_view import *
def analysis(part):
    samples=stack('extended/marginal/moon/mpath_*.csv')
    paths=group(stack('extended/marginal/moon/mlevel_*.csv'),'seed')
    old=group(read('results/marginal_model_runs.csv'),'case law rep')
    frames=group(read('results/marginal_models.csv'),'case law')
    prefix=('partial_'if part else '')+'marginal_moon'
    assert len(samples)==len(set(s['seed']for s in samples))
    if not part:assert len(samples)==len(paths)==48
    for s in samples:
        z=sorted(paths[s['seed'],],key=lambda r:int(r['step']))
        assert len(z)==int(s['steps']) and float(z[-1]['end'])==1. and float(z[0]['start'])==0.
        assert int(s['moves'])==32 and int(s['n'])==16384 and int(s['uniform'])==int(s['rep'])%2
        assert all(float(x['end'])==float(y['start'])for x,y in zip(z,z[1:]))
        assert abs(sum(floats(z,'inc'))+float(s['enter'])-log(float(s['cover']))-float(s['ln']))<1.e-7
        assert float(s['score_err'])<1.e-6 and float(s['dense_err'])<.0002 and float(s['corr'])<.00001
        assert abs(sum(float(s['part'+str(i)])for i in range(6))-1.)<1.e-6
        s['unit_z']=(float(s['unit'])-1.)/max(1.e-15,float(s['unit_se']))
        assert abs(s['unit_z'])<5.
        a,=old[s['case'],s['law'],s['rep']]
        if s['j']=='1':assert abs(float(a['ln_A0'])-float(s['lnA']))<1.e-7
        s.update(arch_BF=float(a['BF_'+s['edge']]),ratio=float(s['BF'])/float(a['BF_'+s['edge']]),
              bar_BF=exp(float(s['bar'])),direct_BF=exp(float(s['direct'])),reduction=label(s['case']))
    ratios=[];reps=[];runs=[];summaries=[]
    for k,g in sorted(group(samples,'case reduction law edge').items()):
        assert len(set(r['rep']for r in g))==len(g)
        if not part:assert len(g)==6
        t=dict(zip('case reduction law edge'.split(),k))
        t.update(n=len(g),BF=mean(floats(g,'BF')),err=stdev(floats(g,'BF'))/sqrt(len(g)) if len(g)>1 else None,
             bar=mean(floats(g,'bar_BF')),prior=mean(floats(g,'direct_BF')))
        for a in [0,1]:
            h=[r for r in g if int(r['uniform'])==a]
            if h:t['proposal'+str(a)]=mean(floats(h,'BF'))
        join(t,g,'ln BF ratio bar_BF arch_BF direct_BF overlap split cover families big_family direct_eff direct_peak steps unit_z')
        for a in 'm05 m16 m50 m84 m95 q05 q50 q95 P05 P50 P95 jitterB50 mb05 mb50 mb95 below80 outside heavy alpha50 part0 part1 part2 part3 part4 part5 star_period_30 star_period_121 star_period_72'.split():
            if floats(g,a):t[a]=median(floats(g,a))
        t['caution']=int(len(g)<6 or (t['ln_hi']-t['ln_lo']>.25) or t['overlap_lo']<.1 or
              max(map(abs,floats(g,'split')))>.1 or t['families_lo']<100. or t['big_family_hi']>.05 or
              (len(g)==6 and abs(log(t['proposal1']/t['proposal0']))>.12))
        ratios.append(t)
    for k,g in sorted(group(samples,'case law rep').items()):
        if part and len(g)!=2:continue
        assert len(g)==2
        a,=old[k]
        b,=[r for r in g if r['edge']=='B0'];ab,=[r for r in g if r['edge']=='AB_A']
        l1,l2,l3=map(float,[ab['lnA'],b['ln'],ab['ln']])
        t=dict(case=k[0],reduction=label(k[0]),law=k[1],rep=k[2],uniform=b['uniform'],**gaps({0:0.,1:l1,2:l2,3:l1+l3}))
        t.update(ln_AB_B=l1+l3-l2,closure=l1+l3-l2-float(a['ln_AB_B']),
                 original_B0=float(a['BF_B0']),original_AB_A=float(a['BF_AB_A']))
        reps.append(t)
    for k,g in sorted(group(reps,'case law').items()):
        if not part:assert len(g)==6
        sub=[r for r in ratios if (r['case'],r['law'])==k];assert len(sub)==2
        t=dict(case=k[0],reduction=label(k[0]),law=k[1],n=len(g))
        for a in ['A0','B0','AB_A','AB0','mixed','BA']:
            t[a]=mean(floats(g,'BF_'+a))
            join(t,g,'BF_'+a)
        join(t,g,'closure original_B0 original_AB_A')
        oldfit,=frames[k]
        t.update(AB_B=t['AB0']/t['B0'],combined=(t['B0']+t['AB0'])/(1.+t['A0']),
                 conditional=t['AB0']/t['A0'],old_B0=oldfit['B0'],old_AB_A=oldfit['AB_A'],
                 warn_A=int(oldfit['warnA'] in ('True','1')),warn_B=max(x['caution'] for x in sub),
                 peak=max(x['big_family_hi']for x in sub),low=min(x['families_lo']for x in sub))
        t['closure']=log(t['AB_B']/float(oldfit['AB_B']))
        t['warn']=int(t['warn_A']or t['warn_B']or abs(t['closure'])>.18 or max(map(abs,floats(g,'closure')))>.35)
        summaries.append(t)
    if not part:assert len(summaries)==4 and len(reps)==24 and len(ratios)==8
    summary(prefix+'_runs',samples);summary(prefix+'_B',ratios)
    summary(prefix+'_paths',reps);summary(prefix,summaries)
if __name__=='__main__':analysis('--part'in sys.argv)
