"""Analyze the G 239-25 integrals without pooling Keck reductions.
Odd model indices add a body on A. Each posterior is checked against
a separately normalized forecast for the independent SOPHIE series.
"""
from robust_summary import *
from statistics import mean,stdev
def label(c):return 'CLS' if '-cls' in c else 'HIRES'
def lmean(g,k):return lse(floats(g,k))-log(len(g))
def fraction(v):return sum(v)/len(v)
def validation():
    r=stack('extended/marginal/pilot_*.csv')
    assert len(r)==88 and max(abs(v)for v in floats(r,'z'))<6.
    summary('marginal_proposal',r)
    rows=[]
    for name in ['local','pi']:
        s=read('extended/marginal/'+name+'.csv')
        for r in s:
            assert max(abs(float(r[k]))for k in ['rel','state','v','par','branch'])<1.e-6
            if r['rep']!='-1':assert max(float(r[k])for k in ['fixed','none','all','trim','bad200'])<.0002
            r.update(device=name)
        rows.extend(s)
    summary('marginal_checks',rows)
def paths(data,levels,prefix,part):
    g=group(data,'seed')
    steps=group(levels,'seed')
    samples=[];increments=[]
    for (seed,),a in g.items():
        t=a[0]
        assert len({r['test'] for r in a})==len(a)==6
        r,=[v for v in a if v['law']==v['test']]
        assert abs(float(r['change']))<1.e-9 and float(r['outside'])==0.
        assert max(float(r[k]) for k in ['err_quad','err_recalc','low_corr','high_corr'])<.0002
        b=sorted(steps[seed,],key=lambda z:int(z['idx']))
        assert int(r['nstep'])==len(b) and float(b[-1]['end'])==1.
        assert abs(float(r['lnBF'])-float(r['enter'])-sum(floats(b,'increment')))<1.e-8
        assert all(float(s['end'])>float(s['start'])for s in b)
        assert abs(float(r['ln_relative'])-float(r['lnBF'])-float(r['low_pred']))<1.e-8
        samples.append(dict(r,reduction=label(r['case'])))
    stats=[];cross=[];forecast=[]
    for fields,h in group(samples,'case j law scheme').items():
        c,j,law,scheme=fields
        if not part and scheme=='guide':assert len(h)>=6
        kind='A0' if j=='1' else 'AB_B'
        q=dict(reduction=label(c),case=c,edge=kind,law=law,scheme=scheme,runs=len(h),states=sum(floats(h,'n')))
        mu=lmean(h,'lnBF');q.update(BF=exp(mu),ln=mu,scatter=stdev(floats(h,'lnBF')) if len(h)>1 else 0.)
        join(q,h,'lnBF low_pred base_eff families parents big_family high_corr low_corr err_quad nstep enter')
        q.update(lo=exp(q['lnBF_lo']),hi=exp(q['lnBF_hi']),weak_parents=int(q['families_lo']<100 or q['big_family_hi']>.05),
              spread=q['lnBF_hi']-q['lnBF_lo'])
        q['warn']=int(q['spread']>.35 or q['weak_parents'] or len(h)<3)
        for k in h[0]:
            if k.startswith('period_') or k in ['node','below80','K5','ecc7','bound']:
                # Combine each band's evidence, not the counts of particles
                # with different normalizing constants.
                mass=mean(float(r[k])*exp(float(r['lnBF'])) for r in h)
                q[k]=mass/q['BF']
                if k.startswith('period_'):q['part_'+k[7:]]=mass
                join(q,h,k,[min,max],['lo','hi'])
            if k in ['P05','P50','P95','K50','MB50','primary50','alpha50','q50','mA50','e50']:
                q[k]=median(floats(h,k))
        stats.append(q)
    for fields,h in group(data,'case j law test scheme').items():
        c,j,law,test,scheme=fields
        q=dict(case=c,reduction=label(c),edge='A0' if j=='1' else 'AB_B',law=law,test=test,scheme=scheme,nrun=len(h))
        ref=[t for t in stats if t['case']==c and t['edge']==q['edge'] and t['scheme']==scheme and t['law']==test]
        q.update(ln_mean=lmean(h,'ln_relative'),peak=max(floats(h,'peak')),min_eff=min(floats(h,'eff')))
        join(q,h,'change ln_relative')
        q.update(warn=int(q['peak']>.05 or q['min_eff']<100. or q['ln_relative_hi']-q['ln_relative_lo']>.35))
        if ref:
            base,=ref
            q.update(direct=base['ln']+base['low_pred_mid'])
            q.update(discrepancy=q['ln_mean']-q['direct'])
        cross.append(q)
    for (c,j,scheme),h in group(samples,'case j scheme').items():
        z=group(h,'law r')
        for (law,r),(v,) in z.items():
            if law=='none' or ('none',r) not in z:continue
            ref,=z['none',r]
            u,=[d for d in g[ref['seed'],] if d['test']==law]
            inc=float(v['lnBF'])-float(ref['lnBF'])
            score=float(u['change'])-float(v['low_pred'])
            t=dict(case=c,reduction=label(c),edge='A0' if j=='1' else 'AB_B',law=law,scheme=scheme,rep=r,
                     fitted=inc,predicted=score,difference=score-inc,weight=float(u['peak']),effective=float(u['eff']))
            for col in ('30','121','72'):
                m='period_'+col
                if min(float(ref[m]),float(v[m]))>0.:
                    t['change_'+col]=inc+log(float(v[m])/float(ref[m]))
            increments.append(t)
    for keys,h in sorted(group(increments,'case reduction edge law scheme').items()):
        t=dict(zip('case reduction edge law scheme'.split(),keys))
        join(t,h,'fitted predicted difference weight effective change_30 change_72 change_121')
        t.update(runs=len(h),warn=int(t['weight_hi']>.05 or t['effective_lo']<100 or abs(t['difference_mid'])>.15))
        forecast.append(t)
    summary(prefix+'_runs',samples);summary(prefix+'_star',stats);summary(prefix+'_cross',cross)
    summary(prefix+'_predict_runs',increments);summary(prefix+'_predict',forecast)
    return samples,stats
def bridges(rows,samples,star,prefix,part):
    stats=[];repeats=[];combined=[];pred=[]
    for (c,law,scheme,edge),h in group(rows,'case law scheme edge').items():
        assert len(set(t['r'] for t in h))==len(h)
        if not part:assert len(h)==6
        assert all(abs(exp(float(t['ln']))-float(t['BF']))<1.e-7 for t in h)
        a=dict(case=c,reduction=label(c),law=law,scheme=scheme,edge=edge,runs=len(h),
               BF=exp(lmean(h,'ln')))
        join(a,h,'BF ln overlap split half ess peak low_ess high_ess admissible covered lowpred highpred long heavy below80')
        for k in ['m05','m50','m95','period05','period50','period95','q50','mb05','mb50','mb95','alpha50']:
            a[k]=median(floats(h,k))
        a.update(warn=int(a['ln_hi']-a['ln_lo']>.32 or a['ess_lo']<100. or a['overlap_lo']<.1 or
               a['peak_hi']>.05 or a['split_hi']>.1 or len(h)<3))
        stats.append(a)
    t=group(samples,'case law scheme r j')
    for (c,law,scheme,r),h in group(rows,'case law scheme r').items():
        if part and len(h)!=2:continue
        assert len(h)==2
        b,=[u for u in h if u['edge']=='B0']
        ab,=[u for u in h if u['edge']=='AB_A']
        a,=t[c,law,scheme,r,'1']
        ab2,=t[c,law,scheme,r,'3']
        for x,k in [(a,'lnA0'),(ab2,'lnAB_B')]:assert abs(float(ab[k])-float(x['lnBF']))<1.e-8
        l1,l2,l3,l4=map(float,[a['lnBF'],b['ln'],ab['ln'],ab2['lnBF']])
        u=dict(case=c,reduction=label(c),law=law,scheme=scheme,rep=r,**gaps({0:0.,1:l1,2:l2,3:l1+l3}))
        u.update(ln_AB_B=l4,BF_AB_B=exp(l4),other_AB_A=exp(l2+l4-l1),
            other_mixed=exp(l2)*(1.+exp(l4))/(1.+exp(l1)),check=l2+l4-l1-l3,
            pred0=float(b['lowpred']),pred2=float(b['highpred']),
            pred0_alt=float(a['low_pred']),pred2_alt=float(ab2['low_pred']))
        repeats.append(u)
    for key,h in sorted(group(repeats,'case law scheme').items()):
        c,law,scheme=key
        st=[u for u in star+stats if (u['case'],u['law'],u['scheme'])==key]
        assert len(st)==4
        a=dict(case=c,reduction=label(c),law=law,scheme=scheme,runs=len(h))
        join(a,h,'check pred0 pred2 pred0_alt pred2_alt other_mixed other_AB_A')
        for k in ['A0','B0','AB_A','AB_B','mixed','AB0','BA']:
            join(a,h,'BF_'+k)
            a[k]=mean(floats(h,'BF_'+k))
        a.update(satellite=(a['B0']+a['AB0'])/(1.+a['A0']),
            closure=log(mean(float(r['BF_B0'])*float(r['BF_AB_B']) for r in h)/a['AB0']),
            warnA=any(v['warn'] for v in st if v['edge'] in ('A0','AB_B')),
            warnB=any(v['warn'] for v in st if v['edge'] in ('B0','AB_A')))
        a['warn']=int(a['warnA'] or a['warnB'] or abs(a['closure'])>.15 or max(abs(x)for x in floats(h,'check'))>.32)
        combined.append(a)
    pair=group(repeats,'case scheme rep law')
    for (c,scheme,r,law),(u,) in pair.items():
        if law=='none' or (c,scheme,r,'none') not in pair:continue
        ref,=pair[c,scheme,r,'none']
        a=dict(case=c,reduction=label(c),scheme=scheme,rep=r,law=law)
        for k in ['A0','B0','AB_A','AB_B','mixed','AB0','BA']:
            a[k]=float(u['ln_'+k])-float(ref['ln_'+k])
        a.update(direct=u['pred2']-u['pred0'],other=u['pred2_alt']-u['pred0_alt'])
        pred.append(a)
    summary(prefix+'_B',stats)
    summary(prefix+'_model_runs',repeats)
    summary(prefix+'_models',combined)
    summary(prefix+'_forecast_all',pred)
    return stats,combined
if __name__=='__main__':
    part='--part' in sys.argv
    prefix='early_marginal' if part else 'marginal'
    validation()
    samples,star=paths(stack('extended/marginal/path_*.csv'),stack('extended/marginal/levels_*.csv'),prefix,part)
    stats,combined=bridges(stack('extended/marginal/edge_*.csv'),samples,star,prefix,part)
    if not part:
        assert len(samples)==48 and len(star)==len(stats)==8 and len(combined)==4

