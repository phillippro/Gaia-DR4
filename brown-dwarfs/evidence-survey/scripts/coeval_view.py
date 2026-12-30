"""Combine stellar/light constraints, preserving each run as a replicate.

Only rows whose label is pooled have quantiles of an actual mixture.
Shared proposal draws do not provide independent evidence for a model.
"""
from cold_long_view import *
from statistics import mean
def spread(g,n):
    x=floats(g,n)
    return max(x)-min(x)
def validate():
    raw=read('cold/bol/validation.csv');all=[]
    for (k,),v in group(raw,'band').items():
        x=floats(v,'resid')
        all.append(dict(band=k,n=len(x),mean=mean(x),median=median(x),mad0=median(abs(r)for r in x),
              rms=sqrt(mean(r*r for r in x)),above05=mean(abs(r)>.5 for r in x)))
    summary('coeval_validation',all)
    ref=stack('cold/bol/0.25*range.csv')
    check={(v['key'],v['grid'],v['criterion'],v['age_cut']):v for v in ref}
    a=stack('cold/bol/0.1_*range.csv')
    assert len(a)==len(check)==280
    for r in a:
        v=check[r['key'],r['grid'],r['criterion'],r['age_cut']]
        if r.get('top') and v.get('top'):r['mesh_shift']=float(r['top'])-float(v['top'])
    summary('coeval_grid',a)
    summary('coeval_input',read('cold/bol/obs.csv'))
def native():
    z=stack('cold/light/co_*csv')
    assert max(floats(z,'qr'))<1.e-6
    results={}
    for (k,m),g in sorted(group([v for v in z if int(v['n'])>=500],'key mode').items()):
        a=floats(g,'condZ')
        q=dict(key=k,mode=m,case=g[0]['case'],n=len(a),live=g[0]['n'],ln=lmean(a),lo=min(a),hi=max(a),range=max(a)-min(a),
           se0=median(floats(g,'err')),min_eff=min(floats(g,'ess')),peak=max(floats(g,'peak')),QR=max(floats(g,'qr')))
        for name in ('phot','period50','period95','period05','m150','m250','f50','alpha50','bG50','bK50','below','outside','edge','bound2'):
            q['rep_'+name]=median(floats(g,name))
        q['alias_span']=spread(g,'period50')
        q['flag']=int(q['range']>.8 or q['alias_span']>.1*q['rep_period50'])
        results[k,m]=q
    summary('coeval_native',list(results.values()))
    return results
def comparison(direct):
    rad=stack('cold/radial/iso_*csv')
    curve={r['case']:{'logz':float(r['logz']),'check':float(r['check'])}for r in read('results/cold_curvature.csv')}
    for n,lim in [('qr',1.e-6),('covariance',1.e-5),('mesh',.001),('quadrature',1.e-6),('jacobian',1.e-6)]:
        assert max(floats(rad,n))<lim
    z=[r for r in rad if int(r['n'])>=65536]
    out={}
    for (k,m),g in sorted(group(z,'key mode').items()):
        ref=g[0]['base']
        assert all(t['base']==ref for t in g)
        assert len(g)==len(set(t['rep']for t in g))==len(set(t['seed2']for t in g))
        assert len(g) in (4,6)
        # Each source is an independent numerical estimate of the same
        # posterior. Average conditional multipliers within a source first.
        origins=[]
        for name,u in sorted(group(g,'origin').items()):
            assert len(u)==len(g)//2 and spread(u,'refZ')<1.e-9
            origins.append((float(u[0]['refZ']),lmean(floats(u,'delta'))))
        assert len(origins)==2
        src=lmean([p[0]for p in origins])
        ratio=lmean([p[1]for p in origins])
        cal=src+ratio
        q=dict(key=k,mode=m,ref=ref,replicates=len(g),proposal_count=len(origins),count=sum(floats(g,'n')),lnZ_ti=src,
               lnZ_light=lmean(floats(g,'phot')),delta=ratio,lnZ_cond=cal,lnZ_paired=lmean([a+b for a,b in origins]),
               source_range=spread(g,'refZ'),delta_range=spread(g,'delta'),source_delta_diff=abs(origins[0][1]-origins[1][1]),
               delta_min=min(floats(g,'delta')),delta_max=max(floats(g,'delta')),light_range=spread(g,'phot'),ess=min(floats(g,'ess')),
               max_weight=max(floats(g,'peak')),effective_sky=min(floats(g,'outer')),worst_first=max(floats(g,'first')),
               worst_odd=max(floats(g,'half')),worst_quad=max(floats(g,'quadrature')),worst_QR=max(floats(g,'qr')))
        refmodel=oracle(ref,curve)
        if refmodel:
            q.update(ln_vs0=cal-refmodel['base'],ln_curvature=cal-refmodel['curve'],best=refmodel['best'])
        if (k,m) in direct:
            b=direct[k,m]
            q.update(native=b['ln'],native_gap=cal-b['ln'],native_range=b['range'],native_flag=b['flag'])
        for v in ('m150','m250','period50','f50','alpha50','bK50','bG50','age50','ecc50','T150','T250','logL50',
             'edge','outside','below','cold','bound2','pin','beyond'):
            q['rep_'+v]=median(floats(g,v))
        q['flag']=int(q['delta_range']>.25 or q['max_weight']>.03 or q['ess']<250 or q['worst_first']>.3)
        out[k,m]=q
    assert len(out)==56
    for (k,m),r in out.items():
        std=out[k,'std']
        if r['ref']==std['ref']:
            r['delta_vs_std']=r['delta']-std['delta']
            r['joint_vs_std']=r['delta_vs_std']+r['lnZ_light']-std['lnZ_light']
    summary('coeval_scores',list(out.values()))
    return out
def physical_table(table):
    raw=stack('cold/forecast/pooled_*csv')
    forecast=stack('cold/forecast/series_*csv')
    control=stack('cold/forecast/miri_*csv')
    assert len(raw)==48 and len(control)==180
    assert len(set((r['key'],r['mode'],r['screen'],r['date'])for r in forecast))==len(forecast)
    for t in raw:
        p=table[t['key'],t['mode']]
        assert int(t['draws'])==8192*p['replicates']
        if t['screen']=='flat':
            for n in ('m150','m250','period50','f50'):
                assert abs(float(t[n])/p['rep_'+n]-1.)<.15
            for n in ('ln_vs0','ln_curvature','delta_vs_std','flag'):
                if n in p:t[n]=p[n]
        # An arbitrarily dark prescription is an indicator, never a
        # measured or extrapolated 88 magnitude contrast.
        for name in list(t):
            if name.startswith('contrast') and float(t[name])>40.:t[name]=''
    summary('coeval_binary',raw)
    summary('coeval_prediction',forecast)
    summary('coeval_miri',control)
    picks=[]
    for (k,m,screen),g in sorted(group(forecast,'key mode screen').items()):
        y=[r for r in g if r['date'].startswith('20')]
        assert len(y)==72
        for end in ('2027','2029','2032'):
            f=[r for r in y if float(r['elong'])>=90. and r['date'][:4]<=end]
            for score in ('r20k3','r30k5','v5k3','sep05'):
                top=max(f,key=lambda r:float(r[score]))
                picks.append(dict(metric=score,through=end,**top))
    summary('coeval_windows',picks)
    for t in raw:
        if t['screen']=='flat'and t['mode']=='std':
            p=table[t['key'],'std']
            print(t['key'],*[round(float(t[i]),3)for i in 'period50 m150 m250 bG50 bK50 f50'.split()],
                'ln versus curve',round(float(t['ln_curvature']),2),'sub',round(table[t['key'],'sub']['delta_vs_std'],2),
                'origins',round(p['source_range'],2),'ratio',round(p['delta_range'],2),p['flag'])
def run_all():
    validate()
    t=comparison(native())
    physical_table(t)
if __name__=='__main__':run_all()
