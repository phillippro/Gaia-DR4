"""Exposure-integrated TESS injection recovery with one test per field.

A crossing means the finite-exposure input dims at least one sample.
A detection here is a correct blind ephemeris above BOTH empirical
thresholds. Scrambled Sobol batches give an integration-error diagnostic,
not a confidence interval for the survey or for the noise model.
"""
from ffi_view import F,summary,read,bound,labels,group,eq,median,mean,stdev,sqrt,floats
import numpy as np
def evaluate(z):
    w=np.array(floats(z,'prob'))
    h=np.array(floats(z,'hit'))
    v=np.array(floats(z,'multiple'))
    a=dict(n=len(h),pp=mean(w),single_or_none=sum(1.-v),eligible=sum(v),
           exact=sum(floats(z,'recovered')),above=sum(floats(z,'over')),
           alias=sum(floats(z,'harmonic')),other=sum(floats(z,'off')),
           found=sum(h),rate=mean(h),given_two=sum(h)/sum(v) if sum(v) else '',
           frac_weighted=w@h/sum(w),isotropic=w@h/len(h),unresolved=sum(floats(z,'single_hit')))
    g=group(z,'rep');e=[mean(floats(t,'hit'))for t in g.values()]
    a.update(reps=len(g),scatter=stdev(e)/sqrt(len(e))if len(e)>1 else '',
             lo_batch=min(e),hi_batch=max(e))
    for k in ('formal','processed','retained','duration','events','power','overlap','max_drop'):
        v=floats(z,k)
        if v:a[k]=median(v)
    assert a['above']==a['found']+a['alias']+a['other']+a['unresolved']
    return a
def recovery():
    ref={r['key']:r for r in read('results/tess_transits.csv')}
    allrows=[];matches={}
    for tag,n,q in [('ffiReference',96,8),('ffiWeak',24,4),('ffiMass',32,4)]:
        a=F(tag,'recovery')
        assert len(a)==n*16 and len(group(a,'job draw'))==len(a)
        bound(a,'check',1.e-8);bound(a,'quad',.0065)
        for _,g in labels(a,'key component radius mass'):
            assert len(g)==q*16 and len({r['seed']for r in g})==q
            assert len(group(g,'rep draw'))==len(g)
        for r in a:
            k=r['key'];t=ref[k]
            assert t['bank']==r['grid']
            vals=lambda key:float(r[key])
            assert .45<=vals('period')<=15. and 0.<=vals('b')<1.+vals('radius')
            coord=(vals('period'),vals('phase'),vals('b')/(1.+vals('radius')))
            ix=eq(r,'key rep draw')
            assert max(abs(np.subtract(coord,matches.setdefault(ix,coord))))<1.e-10
            j=(1.+vals('radius'))/vals('separation')
            assert abs(j-vals('prob'))<1.e-12 and 0.<j<1.
            assert vals('recovered')==int(vals('overlap')>=.45 and vals('drift')<vals('duration'))
            cut=float(t['threshold']);over=vals('power')>cut
            enough=vals('events')>=2
            right=over and bool(int(r['recovered']))
            hit=right and enough and vals('fitEvents')>=2
            harm=over and not right and vals('alias')not in (0.,1.)and vals('overlap')>=.45
            r.update(cut=cut,over=int(over),multiple=int(enough),hit=int(hit),harmonic=int(harm),
                     single_hit=int(right and not hit),off=int(over and not right and not harm))
        allrows+=a
    assert len(allrows)==2432 and len(matches)==256
    totals=[];segments=[]
    for lab,z in labels(allrows,'key mass component flux radius'):
        rec=evaluate(z)
        totals.append(dict(**lab,**rec))
        print(*[lab[k]for k in ('key','mass','component','radius')],int(rec['found']),rec['n'],
              '%.4f'%rec['rate'],'%.4f'%rec['isotropic'])
        for p,q in ((.45,1.),(1.,3.),(3.,7.),(7.,15.01)):
            u=[r for r in z if p<=float(r['period'])<q]
            segments.append(dict(**lab,low=p,high=min(q,15.),**evaluate(u)))
    assert len(totals)==26 and len(segments)==104
    assert sum(r['found']for r in totals)==sum(r['found']for r in segments)
    summary('tess_recovery',totals)
    summary('tess_recovery_period',segments)
    summary('tess_injections',[{k:v for k,v in r.items()if k!='seconds'}for r in allrows])
if __name__=='__main__':recovery()
