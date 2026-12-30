"""One normalized joint evidence per instrument treatment. A narrow
velocity mode and the complementary integration are disjoint, evaluated
on each side of the same comparison. The prior with a changed SOPHIE
covariance uses its own normalization in all four models.
"""
from robust_summary import *
from statistics import mean
from functools import lru_cache
@lru_cache(None)
def unique(path,names):
    a=group(read('results/'+path+'.csv'),names)
    assert all(len(v)==1 for v in a.values())
    return {k:v[0]for k,v in a.items()}
def f(r,k):return float(r[k])
def maximum(g,k):return max((abs(a)for a in floats(g,k)),default=0.)
def estimate(b,j,h):
    return dict(B0=b,A0=j,AB_B=h,AB_A=b*h/j,BA=b/j,mix=b*(1.+h)/(1.+j))
def run(trial=False,part=False):
    prefix='trial_'if trial else 'partial_' if part else ''
    data=stack('tables/vrtest_*.csv'if trial else 'tables/vrjoint_*.csv')
    previous=unique('stellar_combined_sources','key case label src')
    rest=unique('rv_quadrature_sources','key case label src band')
    windows=unique('orbit_window_sources','key case label src band')
    old=unique('stellar_combined','key case label')
    ref=unique('sky_velocity_data','key case rep j tag kind')
    sub=group(data,'key case label rep')
    assert len(sub)==len({r['seed']for r in data})
    if not part:assert len(sub)==(8 if trial else 60)
    tests=[];runs=[];parts=[]
    for (key,case,label,run),g in sorted(sub.items()):
        r=str(int(run)%3)
        assert {s['src']for s in g}=={r} and {int(s['trial'])for s in g}=={int(trial)}
        token=(key,case,label,r)
        a=previous[token];k=a['hd']
        meta=dict(key=key,case=case,hd=k,label=label,rep=run,src=r,seed=g[0]['seed'],
                  particles=g[0]['n'],red=g[0]['nr'],jitter=g[0]['nj'])
        assert len({x['seed']for x in g})==1
        if not trial:assert tuple(int(g[0][n]) for n in ('n','nr','nj'))==((24576,16,40)if int(run)<3 else(16384,24,60))
        compare=[v for v in g if v['preferred']=='1']
        assert len(compare)==(8 if k=='4747' else 12)
        for v in compare:
            assert v['spec']==('H_source_1'if k=='72946'else 'catalog_1000')
        referr=[];high=[];low=[]
        for e in compare:
            t=e['input'];j=int(e['j'])
            if t=='base':
                assert j in (0,2) and f(e,'rate')==1.
                idx=key,case,r,str(j),'main',e['spec']
                if label=='nominal' and idx in ref:referr.append(f(e,'prob')-f(ref[idx],'ln'))
                low.append(f(e,'high')-f(a,'den0'if j==0 else 'denB'))
            else:
                assert j in (1,3)
                u=(rest if t=='rest' else windows)[token+(t,)]
                assert abs(f(e,'rate')-f(u,'A0' if j==1 else 'AB_B'))<1.e-8
                if t!='rest':high.append(f(e,'high')-f(e,'numerator'))
        test=dict(meta,max_sys=maximum(g,'sysvel'),max_variance=maximum(g,'variance'),max_grid=maximum(g,'grid'),
            max_integration=maximum(g,'grid_error'),max_chain=maximum(g,'comparison'),
            max_baseline=max(map(abs,referr),default=None),N_baseline=len(referr),high_shift=max(map(abs,high)),low_shift=max(map(abs,low)))
        assert max(test[k]for k in ['max_sys','max_variance','max_grid'])<1.e-5 and test['max_integration']<.005
        tests.append(test)
        for (s,),u in group(g,'spec').items():
            assert len(u)==len(compare)
            v={j:{e['input']:e for e in u if int(e['j'])==j}for j in range(4)}
            assert set(v[0])==set(v[2])=={'base'} and set(v[1])==set(v[3])
            assert len(v[1])==(3 if k=='4747'else 5)
            for x in u:
                assert abs(f(x,'component')-f(x,'rate')*exp(f(x,'prob')))<1.e-9
                if s=='sky':assert abs(f(x,'prob'))<1.e-9
            z=[sum(f(t,'component')for t in v[j].values())for j in range(4)]
            for j,h in [(1,'A0'),(3,'AB_B')]:
                assert abs(sum(f(t,'rate')for t in v[j].values())-f(a,h))<1.e-8
            q=estimate(f(a,'B0')*z[2]/z[0],z[1]/z[0],z[3]/z[2])
            if s=='sky':assert max(abs(q[h]-f(a,h))for h in ('A0','B0','AB_B','AB_A'))<1.e-8
            for part0 in sorted(v[1]):
                x,y=v[1][part0],v[3][part0]
                out=dict(meta,spec=s,input=part0,change_A=exp(f(x,'prob'))/z[0],change_AB=exp(f(y,'prob'))/z[2],
                    AB_A_implied=f(a,'B0')*f(y,'component')/f(x,'component'),
                    weight_A=f(x,'component')/z[1],weight_AB=f(y,'component')/z[3],
                    update_AB_A=exp(f(y,'prob')-f(x,'prob')))
                if part0!='rest':
                    out['AB_A_direct']=out['update_AB_A']*f(windows[token+(part0,)],'AB_local')
                parts.append(out)
            d=dict(meta,spec=s,reference=int(any(int(p['preferred'])for p in u)),**q)
            for h in ('B0','AB_A','A0','AB_B'):d['update_'+h]=q[h]/f(a,h)
            d.update(top=max(floats(u,'top')),groups=min(floats(u,'groups')),spread=max(floats(u,'spread')),
                    ln0=log(z[0]),lnB=log(z[2]),lnA=log(z[1]/f(a,'A0')),lnAB=log(z[3]/f(a,'AB_B')))
            assert abs(f(d,'lnAB')-f(d,'lnA')-log(d['update_AB_A']))<1.e-7
            runs.append(d)
    rows=[]
    for (key,case,label,s),v in sorted(group(runs,'key case label spec').items()):
        p=old[key,case,label]
        # Repeat the same summary rules as rvc_view. First average over
        # grid refinements sharing one source, then combine sources.
        sets=group(v,'src')
        if not trial and not part:assert sorted(len(g)for g in sets.values())==[2,2,2]
        r=dict(key=key,case=case,hd=p['hd'],label=label,spec=s,reps=len(v),sources=len(sets),
               reference=v[0]['reference'])
        def value(k,fn=mean):return fn(mean(floats(b,k))for b in sets.values())
        est=estimate(value('B0',median),value('A0'),value('AB_B'))
        r.update(est)
        for n in ('A0','B0','AB_A','AB_B'):
            r['before_'+n]=f(p,n);r['ratio_'+n]=est[n]/f(p,n)
        if s=='sky' and len(sets)==3:assert all(abs(r['ratio_'+k]-1.)<1.e-7 for k in ('A0','B0','AB_A','AB_B'))
        join(r,v,'A0 B0 AB_A AB_B update_A0 update_B0 update_AB_A update_AB_B top groups spread')
        r['paired_diff']=max(max(floats(b,k))-min(floats(b,k)) for b in sets.values()for k in ['ln0','lnA','lnB','lnAB'])
        r['warning']=int(int(p['warning']) or r['groups_lo']<100. or r['top_hi']>.05 or r['paired_diff']>.03 or r['spread_hi']>.1)
        rows.append(r)
    for name,q in [('checks',tests),('runs',runs),('modes',parts),('joint',rows)]:summary(prefix+'spectrum_alias_'+name,q)
    for r in rows:
        if r['reference']:print(r['key'],r['case'],r['label'],*(s+'=%.5g'%r[s] for s in ('A0','B0','AB_A','ratio_B0','ratio_AB_A','warning')))
if __name__=='__main__':run('--test'in sys.argv,'--part'in sys.argv)

