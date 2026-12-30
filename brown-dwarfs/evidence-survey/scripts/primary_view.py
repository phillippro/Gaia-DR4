"""Integrals conditional on a stellar period interval. Restore the
log-period interval probability when comparing contributions to the broad
A model. Only the contributions of disjoint intervals can be summed.
"""
from paired_view import *
from wide_profile_view import unique
def run(partial=False):
    root='extended/primary_intervals/'
    a=stack(root+'fit_*.csv')
    b=stack(root+'parent_*.csv')
    tests=stack(root+'verify_*csv')
    paths=stack(root+'bridge_*csv')
    pri=stack('extended/primary_test_*.csv')
    assert max(floats(pri,'fractional'))<1.e-7
    assert max(floats(tests,'err'))<1.e-5
    fit=unique(a+b,'case j rep')
    if not partial:
        assert len(paths)==136 and len(tests)==len(a)==len(b)==68
        assert len(pri)==60
        t=[dict(tag='prior',n=sum(floats(pri,'n')),error=max(floats(pri,'err')),norm=max(floats(pri,'fractional'))),
           dict(tag='posterior',n=sum(floats(tests,'n')),error=max(floats(tests,'err')))]
        summary('primary_checks',t)
    for x in a:
        assert x['j'] in ('1','3')
        assert float(x['Plo'])<=float(x['PA05'])<=float(x['PA95'])<=float(x['Phi'])
        assert abs(log(float(x['Phi'])/float(x['Plo']))/log(30.)-float(x['prior_fraction']))<1.e-12
    missing=set()
    for x in paths:
        r=x['case'];c,band=r.split('+')
        for j in '0123':
            z=fit[r,j,x['rep']]
            assert z['origin']==c and z['region']==band
            if c.startswith('g239') and band in ('G30','G121'):R=3
            else:R=2
        if len([u for u in paths if u['case']==r])<4*R:missing.add(r)
    assert partial or not missing
    cleaned=[{k:v for k,v in z.items() if k not in ('origin','region')} for z in a+b]
    tag='part_primary' if partial else 'primary'
    out=analyze([x for x in paths if x['case'] not in missing],cleaned,tag)
    base=unique(read('results/anchor_summary.csv'),'case')
    edges=unique(read('results/'+tag+'_edges.csv'),'case test')
    results=[]
    for r in sorted(out,key=lambda x:x['case']):
        c=r['case'];origin,band=c.split('+');n=base[origin,]
        old=fit[c,'1','0'];q=float(old['prior_fraction'])
        s=dict(case=c,origin=origin,band=band,low=old['Plo'],high=old['Phi'],share=q,reps=r['reps'],
               closure=r['closure_selected'],moon_warn=r['caution_B'],A_full=n['A0'],A_full_warn=n['host_warn'])
        for k in ('A0','B0','AB_A','AB_B','mix'):s[k]=r['BF_'+k]
        for k in ('A0','AB_B'):
            h=edges[c,k]
            s['ln_'+k]=r['ln_'+k]
            s[k+'_contribution']=q*s[k]
            s[k+'_method']=h['method']
            s[k+'_ns']=h['ln_nested']
            s[k+'_warn']=int(h['caution']=='1' or h['ns_warning']=='1')
            s[k+'_overlap']=h['min_overlap']
            rows=[v for v in paths if v['case']==c and ED[v['small']+v['large']]==k]
            for est in ('nested','bridge'):
                z=floats(rows,est)
                if z:s[k+'_'+est+'_range']=max(z)-min(z)
        s['host_warn']=int(s['A0_warn'] or s['AB_B_warn'] or abs(r['closure_selected'])>.5)
        assert abs(log(s['B0']/float(n['B0'])))<.15
        obs=[x for x in a if x['case']==c and x['j']=='1']
        join(s,obs,'mA50 mA95 KA50 K50_ms mass_edge high_ecc PA50 eA50 aA50 sum_strength')
        if n['host_warn']=='0' and not s['host_warn']:s['share_given_A']=s['A0_contribution']/float(n['A0'])
        results.append(s)
        print(c,*[round(float(s[k]),4) for k in 'A0 A0_contribution B0 AB_A host_warn moon_warn closure K50_ms_mid'.split()])
    if not partial:assert len(results)==15
    sums=[]
    for (c,),r in sorted(group(results,'origin').items()):
        a=sorted(r,key=lambda u:float(u['low']))
        assert all(float(x['high'])<float(y['low']) for x,y in zip(a,a[1:]))
        u=dict(case=c,N=len(r),prior=sum(floats(r,'share')),ln_span=log(30.),
               host_warning=max(floats(r,'host_warn')),broad_warning=r[0]['A_full_warn'])
        for k in ('A0','AB_B'):u[k+'_contribution']=sum(floats(r,k+'_contribution'))
        u['broad_A0']=r[0]['A_full']
        u['AB_A_given_bands']=sum(a['A0_contribution']*a['AB_A']for a in r)/u['A0_contribution']
        u['check_bands']=u['AB_B_contribution']*float(base[c,]['B0'])/u['A0_contribution']
        u['cycle']=log(u['check_bands']/u['AB_A_given_bands'])
        sums.append(u)
    summary(tag+'_bands',results);summary(tag+'_combined',sums)
if __name__=='__main__':run('--partial' in sys.argv)
