"""Source-disjoint calibration and comparison with static and single images.

Match the exact held-out sets before scoring. Treat comparisons as descriptive.
Catalogue selection, convergence and repeat use of scans all matter.
"""
from psf_pair_view import *
from profile_calibration import provenance
REFS=[single,'fixed_drift']
MODELS=['linear_drift','arc_drift','jerk_drift']
times={}
targets={}
for code,k in [('A33','a33'),('B33','w33'),('A34','a34')]:
    for r in read(W+k+'_images.csv'):times[code,r['tid']]=float(r['time'])/8.64e13
    t,=[x for x in read('cold/targets.csv')if x['key']=='w'+code[1:]]
    targets[code]=t[code[0].lower()+'_id']
def held(science,field,meta,name):
    a,sa=science
    b,sb=field
    stars={(r['code'],r['star']):r['source_id']for r in read('results/'+meta+'_holdouts.csv')if r['method']=='field'}
    z=group([r for r in sa+sb if r['code']!='A34'and r['train']=='odd'],'code held')
    f=group([r for r in a+b if r['code']!='A34'and r['train']=='odd'],'code held model')
    assert len(z)==66
    out=[]
    for (code,j),g in sorted(z.items()):
        sid=stars[code,j]if j!='-1'else targets[code]
        for m in MODELS:
            u,=f[code,j,m]
            for ref in REFS:
                v,=f[code,j,ref]
                assert u['seedE']==v['seedE']and u['test_n']==v['test_n']
                r=dict(sample=name,code=code,held=j,source_id=sid,model=m,reference=ref,
                    science=int(j=='-1'),warning=int(u['warning']or v['warning']),
                    warning_model=u['warning'],warning_ref=v['warning'],
                    status_model=u['status'],status_ref=v['status'],ratio=u['ratio'],sep=u['sep_mid'],
                    **compare(g,m,ref))
                assert abs(r['gain']-v['total']+u['total'])<1.e-6
                r['per_visit']=r['gain']/len(g);r['win_rate']=r['win']/len(g)
                r['omit_fraction']=r['remove_largest']/r['baseline']
                out.append(r)
    return out
def rank(out):
    summary('field_motion_tests',out)
    b=[]
    for key,t in labels(out,'sample code model reference'):
        ref,=[z for z in t if z['science']]
        assert not ref['warning'] and len(t)==33
        for quality in ('all','converged'):
            v=[z for z in t if not z['science']and(quality=='all' or not z['warning'])]
            r=dict(**key,quality=quality,n=len(v),excluded=32-len(v),science_visits=ref['test_n'],
                   comparison_positive=sum(z['gain']>0. for z in v))
            for c in ('gain','fraction','mid','remove_largest','win_rate','omit_fraction','per_visit'):
                r[c]=ref[c];r[c+'_rank']=1+sum(z[c]>=ref[c] for z in v)
                r[c+'_max']=max((z[c]for z in v),default='')
                r[c+'_med']=median(z[c]for z in v)if v else ''
            b.append(r)
    summary('field_motion_ranks',b)
def totals(v,name):
    x=[]
    for r in v:
        if family(r['train'])=='strips':continue
        x.append(dict(**r,scheme=family(r['train']),day=times[r['code'],r['tid']]))
    results=[]
    for lab,g in labels(x,'code scheme'):
        key=lab['code'];n,ccds=N[key]
        assert len(g)==n==len(set(r['tid']for r in g)) and sum(floats(g,'n'))==ccds
        for m in MODELS:
            for ref in REFS:
                r=dict(sample=name,**lab,model=m,reference=ref,**compare(g,m,ref))
                for size,q in [(1.,'day'),(3.,'three_day'),(30.,'month')]:
                    bins=defaultdict(float)
                    for y in g:bins[floor(y['day']/size)]+=float(y[ref])-float(y[m])
                    vals=list(bins.values())
                    r[q+'_count']=len(vals);r[q+'_wins']=sum(t>0. for t in vals)
                    r[q+'_omit_best']=sum(vals)-max(vals)
                results.append(r)
    return results
def main():
    a=check_folds('epFoldMain',42);s=totals(a[1],'initial')
    b=check_folds('epField',64,'epFixMotion')
    f=held(a,b,'gaia_profile','initial')
    if '--full'in sys.argv:
        provenance(True)
        q=check_folds('quietFold',42)
        assert len(q[0])==252
        summary('quiet_validation',q[0])
        b=check_folds('quietField',64)
        f+=held(q,b,'quiet','quiet')
        s+=totals(q[1],'quiet')
        r=rows('skyQuiet','joint');assert len(r)==18
        for k in ('check','numeric','derivative'):bound(r,k,1.e-5)
        assert all(int(t['status'])>0 and t['rank']==t['npar']for t in r)
        summary('quiet_joint',[oriented(t)for t in r])
    rank(f)
    summary('prediction_robustness',s)
if __name__=='__main__':main()
