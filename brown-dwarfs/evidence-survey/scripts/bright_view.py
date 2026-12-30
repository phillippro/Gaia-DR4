"""Checks and reductions for the stellar controls and linked orbits.
Never combine different reductions or different periods as independent
evidence. Separate the warning on a difficult alternative from the
warning on the model required for the scientific conclusion.
"""
from rvfield_view import *
prefix='cold/rvfield/'
def labels(rows,fields):
    for k,g in sorted(group(rows,fields).items()):
        yield dict(zip(fields.split(),k)),g
def rms(g,k):
    return stdev(floats(g,k))if len(g)>1 else 0.
def names():
    return {r['key']:r for r in read('cold/targets.csv')}
def orbital():
    d=[r for r in stack(prefix+'orbit/w*.csv')if r['key']!='w14']
    z=group(stack(prefix+'zeros/*.csv'),'key model')
    out=[]
    for idx,g in labels(d,'key model'):
        k=idx['key'];m=idx['model'];t=z[k,m]
        assert len(t)==int(g[0]['nj']) and len(set(r['site']for r in t))==len(t)
        d0={i:sum(floats(t,i))for i in ('96','384','512','640')}
        err=max(abs(d0[i]-d0['640'])for i in ('384','512'))
        assert err<1.e-6
        raw=avg(g,'zero')
        assert min(abs(raw-d0[k]) for k in ('96','384'))<1.e-5
        base=avg(g,'logZ')
        v=dict(**idx,n=g[0]['n'],sites=g[0]['sites'],**qa(g))
        v.update(logZ=base,zero=d0['640'],over_zero=base-d0['640'],initial_zero=raw,delta96=d0['96']-d0['640'],
             zero_error=err,Z_range=spread(g,'logZ'),Z_sd=rms(g,'logZ'))
        v.update({p:g[0][p] for p in 'period_lo period_hi K_lo K_hi sigma_e e_max mass_ref'.split()})
        quant(v,g,'P e K mmin asin')
        stats(v,g,' '.join(k for k in g[0]if k.startswith('sig_') and k.endswith('50')))
        v['warning']=int(v['Z_range']>.2 or v['peak']>.03 or v['least_ess']<200 or v['qr']>1.e-6)
        out.append(v)
    assert len(z)==len(out)==16
    summary('bright_velocity',out)
def linked():
    d=stack(prefix+'bright/*.csv')
    out=[]
    for row,g in labels(d,'key frame rv term'):
        solo=int(g[0]['isolated'])
        assert all(int(v['isolated'])==solo for v in g)
        assert max(floats(g,'qr_solo'))<1.e-5
        v=combine(g)
        row.update(**v,isolated=solo,light_factor=g[0]['factor'],max_qr_solo=max(floats(g,'qr_solo')))
        row['sky_warning']=int(v['least_ess']<200 or v['peak']>.03 or v['scatter']>.25 or v['qr']>2.e-5 or v['low_grid']>.003)
        row['swap_warning']=int(v['min_swap']<200 or v['peak_swap']>.03 or spread(g,'logswap')>.25 or row['sky_warning']or solo)
        row['flag']=row['sky_warning']
        if solo:
            for k in ['swap','A_swap','swap_null','min_swap','peak_swap']:row[k]=''
        out.append(row)
    assert len(d)==560
    summary('bright_astrometry',out)
    main=[r for r in out if r['term']=='primary' and r['rv']==('check'if r['key']=='w14'else 'base')]
    chart={(r['key'],r['frame']):r for r in main}
    hyp=[]
    for k in sorted({r['key']for r in main}):
        f='orbitacc' if k in ('w05','w07','w14')else 'nohip'
        x=chart[k,f+'_solo']
        if k=='w14':
            y=next(r for r in read('results/hip54597_astrometry.csv')if r['frame']==f and r['term']=='primary' and r['rv']=='check')
            sw=y['flag'];flag=y['flag']
        else:
            y=chart[k,f];sw=y['swap_warning'];flag=y['sky_warning']
        assert x['qr']<1.e-5 and float(y['qr'])<1.e-5
        a=names()[k]
        row=dict(key=k,A=a['label_A'],B=a['name'],frame=f,rv=x['rv'],nA=y['nA'],nH=y['nH'],nB=y['nB'],
                 A_zero=y['A_null'],A_only_zero=x['A_null'],A_swap=y['A_swap']if not int(sw)else '',swap_warning=sw,
                 A_flag=flag,solo_flag=x['sky_warning'],A_ess=y['least_ess'],solo_ess=x['least_ess'],A_only_period=x['period50'],A_only_mass=x['mass50'])
        for q in ['period','K','e','mass','i_north','alpha','pi','ja','jb']:
            for j in ('16','50','84'):row[q+j]=y[q+j]
        hyp.append(row)
    summary('bright_location',hyp)
def zrow(g):
    q=qa(g)
    assert q.get('qr',0.)<2.e-5 and q.get('velocity',0.)<.002
    q.update(logz=avg(g,'logz'),sd=rms(g,'logz'),spread=spread(g,'logz'))
    for field in ['rvcheck','rv_rule','rule_sky','parity','test','mirror','original','abs_jd','exposure']:
        x=floats(g,field)
        if x:q[field]=max(map(abs,x))
    assert q.get('parity',0.)<1.e-8 and q.get('rvcheck',0.)<1.e-6
    for field in ['ess_base','base_ess','unique']:
        if floats(g,field):q[field]=min(floats(g,field))
    for k in ('nA','nB','nH','nRV','scaleB','screen','stable'):
        if floats(g,k):q[k]=mean(floats(g,k))
    q['warning']=int(q['peak']>.05 or q['least_ess']<150 or q['sd']>.08 or q['spread']>.30 or q.get('ess_base',1000.)<200 or q.get('base_ess',1000.)<200 or q.get('rv_rule',0.)>.001)
    return q
def paired(g,top,bottom):
    p={x['rep']:float(x['logz'])for x in g if x['term']==top}
    r={x['rep']:float(x['logz'])for x in g if x['term']==bottom}
    assert p.keys()==r.keys()
    v=[p[k]-r[k]for k in p]
    return logavg(list(p.values()))-logavg(list(r.values())),stdev(v),min(v),max(v)
def residuals(tag):
    single=tag=='singles'
    d=stack(prefix+tag+'/score*.csv')
    keys='key model frame band timing' if single else 'key rv frame band light'
    terms=[];test=[]
    for label,g in labels(d,keys):
        if not single:label['model']=label.pop('rv')
        label['analysis']=tag
        r={}
        for (name,),v in group(g,'term').items():
            q=dict(**label,term=name,**zrow(v))
            if single:
                quant(q,v,'p e K scale_mass alpha jA jB pi mB')
                q['mass_meaning']=('mass on B giving the same reflex'if name.startswith('mirror')else ('B mass' if name=='B'else 'A planet mass'))
            else:
                quant(q,v,'P_B B_m alpha_B K_match M_match P_A A_m K_A alpha_A')
            r[name]=q
            terms.append(q)
        a,b=('A','AB')if single else ('planet','both')
        d1,s1,l1,h1=paired(g,b,a)
        z=r['B']
        base={k:z[k]for k in ('nA','nB','nH','nRV','N','reps','qr')}
        assert z['reps']>=4
        q=dict(**label,**base,logB=z['logz'],B=exp(z['logz']),B_sd=z['sd'],B_flag=z['warning'],
              logA=r[a]['logz'],A_sd=r[a]['sd'],log_both=r[b]['logz'],logAB_A=d1,AB_A=exp(d1),paired_sd=s1,
              paired_min=l1,paired_max=h1,A_flag=r[a]['warning'],both_flag=r[b]['warning'],
              joint_flag=int(r[b]['warning']or r[a]['warning']or s1>.05),
              mirror_sky=r['mirror_sky']['logz'],mirror_sky_flag=r['mirror_sky']['warning'],
              mirror_rv=r['mirror_rv']['logz'],mirror=r['mirror']['logz'],mirror_flag=r['mirror']['warning'],
              B_mirror=z['logz']-r['mirror']['logz'],B_min=z['least_ess'],A_min=r[a]['least_ess'],both_min=r[b]['least_ess'],
              mirror_min=r['mirror']['least_ess'],screen=z.get('screen',''),mean_parallax=z.get('pi50',''))
        if single:
            q.update(A_prior=r['A_prior']['logz'],mirror_prior=r['mirror_prior']['logz'])
        if 'planet_screen'in r:
            assert 'both_screen'in r
            a1,sc,_,_=paired(g,'both_screen','planet_screen')
            q.update(screened_logA=r['planet_screen']['logz'],screened_AB_A=exp(a1),screened_sd=sc,
                     screened_flag=int(r['planet_screen']['warning']or r['both_screen']['warning']))
        test.append(q)
    return terms,test
def bins(tag):
    s=tag=='singles';src=stack(prefix+tag+('/bins_*.csv'if s else '/cells_*.csv'))
    keys='key model frame band timing lo hi'if s else 'key rv frame band light low high'
    out=[]
    for lab,g in labels(src,keys):
        if not s:lab.update(model=lab.pop('rv'),lo=lab.pop('low'),hi=lab.pop('high'))
        es=min(floats(g,'ess'))if s else min(floats(g,'ess0')+floats(g,'ess1'))
        lab.update(analysis=tag,runs=len(g),logB=avg(g,'B'),sd_B=rms(g,'B'),logAB_A_mean=avg(g,'AB_A'),
                   sd_AB_A=rms(g,'AB_A'),min_ess=es)
        lab['warning']=int(es<150 or lab['sd_AB_A']>.08)
        out.append(lab)
    return out
def main():
    orbital();linked()
    a,b=residuals('post');c,d=residuals('singles')
    summary('bright_inner_terms',a+c);summary('bright_inner',b+d)
    summary('bright_bins',bins('post')+bins('singles'))
    assert len({q['key']for q in b+d})==10
if __name__=='__main__':main()

