"""Independent sampling of extra planets orbiting the primary. Numerical
warnings take precedence over a ranking when the weights are concentrated.
"""
from paired_view import *
from wide_profile_view import unique
R0='extended/stellar/'
def audit():
    tests=[]
    for test,field in [('stellar','maxerr'),('guide','err')]:
        for env in ['mac','pi']:
            u=read('extended/%s_%s.csv'%(test,env))
            assert max(floats(u,field))<1.e-5
            tests.append(dict(test=test,machine=env,n=sum(floats(u,'n')),max_err=max(floats(u,field))))
    prior=stack("extended/guide_norm_*.csv")
    assert len(prior)==66 and max(floats(prior,'scaled'))<7.
    assert max(floats(prior,'worst'))<.01
    draws=sum(int(g[0]['n']) for g in group(prior,'case style state').values())
    tests.append(dict(test='prior moments',machine='pi',n=draws,max_err=max(floats(prior,'worst')),
           min_norm=min(floats(prior,'integral')),max_norm=max(floats(prior,'integral')),
           max_standardized=max(floats(prior,'scaled'))))
    summary('star_integral_checks',tests)
def table():
    t=stack(R0+'int_*_primary.csv')+stack(R0+'int_*_guided.csv')
    assert len(unique(t,'case edge tag law rep'))==len(t)==420
    src=[]
    for g,a in sorted(group(t,'case edge tag law src').items()):
        r=dict(zip('case edge tag law src'.split(),g))
        r['runs']=len(a);r['N']=int(sum(floats(a,'N')))
        assert len(a)==(3 if r['tag']=='guided' else 2)
        for q in a:
            assert abs(float(q['logBF'])+float(q['log_low'])-float(q['log_high']))<1.e-6
        for k in ('log_low','log_high'):r[k]=lnmean(floats(a,k))
        r['ln']=r['log_high']-r['log_low']
        join(r,a,'logBF',[min,max],['lo','hi'])
        join(r,a,'ess parent',[min],['min']);join(r,a,'peak max_parent half',[max],['max'])
        join(r,a,'K50 mass50 P50 e50 alpha50 pole long',[median],[''])
        src.append(r)
    summary('star_integral_parents',src)
    comb=[]
    for g,x in sorted(group(src,'case edge tag law').items()):
        assert len(x)==2
        r=dict(zip('case edge tag law'.split(),g))
        for k in ('log_low','log_high'):r[k]=lnmean(floats(x,k))
        r['ln']=r['log_high']-r['log_low'];r['BF']=exp(r['ln'])
        for k in ('peak_max','max_parent_max','half_max','logBF_hi'):r[k]=max(floats(x,k))
        for k in ('ess_min','parent_min','logBF_lo'):r[k]=min(floats(x,k))
        r['spread']=r['logBF_hi']-r['logBF_lo']
        r['parent_spread']=abs(x[0]['ln']-x[1]['ln'])
        r['warn']=int(min(r['ess_min'],r['parent_min'])<100 or r['max_parent_max']>.05 or r['half_max']>.35 or r['spread']>.32)
        comb.append(r)
    summary('star_integral_edges',comb)
    base=unique(read('results/anchor_summary.csv'),'case')
    out=[]
    for (case,tag,law),u in sorted(group(comb,'case tag law').items()):
        assert len(u)==2
        a,b=sorted(u,key=lambda v:v['edge'])
        assert a['edge']=='A0' and b['edge']=='AB_B' and abs(a['log_low'])<1.e-7
        q=base[case,];original=float(q['log_B0'])
        # B_old / 0 times the mean change in B prior. Adding A to this
        # model uses the numerator relative to the same B_old posterior.
        la=a['log_high'];lb=original+b['log_low'];both=original+b['log_high']
        r=dict(case=case,tag=tag,law=law,matched=int(law in ('cap13','common','commonSmall')),
            ess=min(x['ess_min'] for x in u),peak=max(x['peak_max'] for x in u),
            half=max(x['half_max'] for x in u),spread=max(x['spread'] for x in u),
            warn=int(a['warn'] or b['warn'] or int(q['moon_warn'])))
        for k,v in zip(['A0','B0','AB_A','AB_B','mix','BA'],[la,lb,both-la,both-lb,
                np.logaddexp(lb,both)-np.logaddexp(0.,la),lb-la]):
            r[k]=exp(v);r['ln_'+k]=v
        same=case if law=='large' else case+'-smallA' if law==('gsmall' if case.startswith('g239') else 'small') else ''
        if (same,) in base:
            d=base[same,];r['check_case']=same
            for k in ('A0','AB_A','AB_B'):
                r['check_'+k]=d[k];r['gap_'+k]=r['ln_'+k]-float(d['log_'+k])
        out.append(r)
    summary('star_integral_mixture',out)
    pk=stack(R0+'peaks_*_guided.csv')
    peaks=[]
    for g,x in sorted(group(pk,'case edge law').items()):
        assert len(x)==72
        y=sorted(x,key=lambda q:-float(q['weight']))
        for i,r in enumerate(y[:12]):peaks.append(dict(r,rank=i+1))
    summary('star_integral_peaks',peaks)
    for q in out:
        if q['tag']=='guided' and q['law'] in ('large','small','gsmall'):
            print(q['case'],q['law'],*(round(q[k],4) for k in ['A0','B0','AB_A','mix','ess','warn']))
if __name__=='__main__':audit();table()
