"""Cross-match every new trajectory against its original input.
The outcome measures consistency with short integrations and possible
late instabilities. It cannot certify survival over the system age.
"""
from assign_orbits_view import *
def compare(w,s,g,sub):
    n=len(g)
    z=outcomes(g,dict(window=w,source=s,**sub))
    for side in ['A','B']:
        lag=lambda a:float(a[side+'_wide_cycles'])
        after=lambda a:a[side+'_status']=='retained'
        before=lambda a:a[side+'_100']=='retained'
        cases=[a for a in g if not after(a)]
        z[side+'_100']=sum(map(before,g))
        z[side+'_100_new']=sum(a[side+'_status']=='retained' or lag(a)>100.00001 for a in g)
        z[side+'_100_mismatch']=sum(before(a)!=(after(a)or lag(a)>100.00001)for a in g)
        z[side+'_new_fail']=sum(before(a)and not after(a)for a in g)
        z[side+'_late']=sum(lag(a)>100.00001 for a in cases)
        z[side+'_new_pass']=sum(not before(a) and after(a)for a in g)
        z[side+'_100_nonexact']=sum(a[side+'_100']!=a[side+'_status'] and not before(a)for a in g)
        z[side+'_old_only']=sum(a[side+'_100']=='retained' and a[side+'_status']!='retained'for a in g)
        z[side+'_100_deviations']=sum(not before(a) and abs(float(a[side+'_100_time'])-lag(a))>.1 for a in g)
        for t in [10,30,100,300,600,1000]:
            z[side+'_survive'+str(t)]=sum(after(a) or lag(a)>t+.00001 for a in g)
        if cases:z[side+'_stop']=median(map(lag,cases))
    return z
def run(part):
    data=stack('tables/swap_long_*csv')
    shorter=stack('tables/tdynamics_*csv')
    primary=group(shorter,'seed trial')
    result=[];strata=[];repeat=[];issues=[];fine=[]
    for a in data:
        r,=primary[a['seed'],a['trial']]
        for k in 'key case window source rep P q mA mB alpha ecc ac ec aB eB relA relB geomA geomB'.split():assert r[k]==a[k]
        assert a['plan']=='1000'
        for t in ('A','B'):
            j=lambda b:a.get(t+'_'+b,'')
            assert j('partial_span')=='False'
            assert j('100')==r[t+'_status'] and j('3')==r[t+'_short']
            a[t+'_short']=j('3')
            a[t+'_fine']=j('fine')
            a[t+'_fine_error']=j('fine_error')
            if j('status')=='retained':assert abs(float(j('wide_cycles'))-1000.)<.0001
            checkpoint=j('status')=='retained'or float(j('wide_cycles'))>100.00001
            if j('fine'):fine.append(dict(side=t,**a))
            if checkpoint!=(j('100')=='retained') or (j('fine')and (j('fine')=='retained')!=(j('status')=='retained')):
                issues.append(dict(side=t,**a))
    for (w,s),g in sorted(group(data,'window source').items()):
        assert w in ('focus','exact')
        result.append(compare(w,s,g,{}))
        for (r,),u in sorted(group(g,'rep').items()):
            repeat.append(compare(w,s,u,dict(rep=r,seed=u[0]['seed'])))
        for q in ['ecc','relA','relB','geomA','geomB']:
            limits=[0.,.3,.6,.81] if q=='ecc' else [0.,40.,140.,180.00001] if 'rel' in q else [0.,1.,2.]
            for a,b in zip(limits,limits[1:]):
                v=[o for o in g if a<=float(o[q])<b]
                if v:strata.append(compare(w,s,v,dict(field=q,lo=a,hi=b)))
        if not part:assert len(g)==256
    if not part:assert len(data)==1536 and len(result)==6 and len(repeat)==12 and len(fine)==24
    prefix=('partial_'if part else '')+'long_swaps'
    for lab,u in [('',result),('_rep',repeat),('_bins',strata),('_fine',fine),('_agreements',[dict(n=len(data),flags=len(issues),fine=len(fine))]),('_issues',issues)]:
        summary(prefix+lab,u)
if __name__=='__main__':run('--part' in sys.argv)
