"""Paired withheld-image predictions and injections on J2325 A."""
from pair_views import *
from math import hypot
ID='tag code model setup'
def compute():
    out=[];att=[];comparisons=[];allrows=[];ng=0
    times=floats(rows('hScan','visits_h30_fixed'),'time')
    span=max(times)-min(times)
    assert 1880.<span<1890.
    for tag,n,modes in [('cvHost',18,3),('cvField',10,2)]:
        trial=rows(tag,'fit');ret=rows(tag,'retain');v=rows(tag,'test')
        assert len(ret)==n*4 and len(trial)==n*29*modes
        assert len(v)==n*241*modes*7
        for r in ret:
            assert 0.<float(r['min_retention'])<=float(r['max_retention'])<1.00001
            assert abs(float(r['retained'])-float(r['injected'])/float(r['baseline']))<2.e-6
        att+=ret
        for r in trial+v:r['scheme']=r['fold'].split('_')[0]
        for lab,a in labels(trial,ID+' mode scheme'):
            assert len(a)==(1 if lab['scheme']=='all'else 4)
            z=dict(**lab,nfold=len(a),rank_drop=sum(int(r['rank'])<int(r['cols'])for r in a))
            for k in 'ntest training testing training_orbit testing_orbit wins orbit_wins extrapolation'.split():z[k]=sum(floats(a,k))
            z['relative_max']=max(floats(a,'relative'))
            z['warning']=int(bool(z['rank_drop']or z['extrapolation']))
            z['near']=sum(abs(1./float(r['P'])-1./161.006737364896)<.5/span for r in a) if lab['mode']!='null'else ''
            join(z,a,'P axis testing_orbit')
            out.append(z)
        for lab,x in labels(v,'code model scheme'):
            u=group(x,'setup mode')
            order=lambda z:sorted(z,key=lambda r:r['tid'])
            main=order(u['base','null']);ref=order(u['base','known'])
            assert len({r['tid']for r in main})==len(main)==241
            for (case,mode),a in u.items():
                test=order(a)
                assert [q['tid']for q in test]==[q['tid']for q in main]
                null=order(u[case,'null'])
                assert max(abs(float(q['raw'])-float(r['raw']))for q,r in zip(main,test))<1.e-6
                assert max(abs(float(q['gain'])+float(r['orbit'])-float(r['gain']))for q,r in zip(null,test))<2.e-6
                b=dict(tag=tag,**lab,setup=case,mode=mode,n=len(test))
                for pred,h in [('base',main),('signal',ref),('own',null)]:
                    delta=[float(q['gain'])-float(r['gain'])for q,r in zip(test,h)]
                    mx=max(delta);mn=min(delta)
                    b['vs_'+pred]=sum(delta);b['wins_'+pred]=sum(x>0. for x in delta)
                    b['median_'+pred]=median(delta);b['omit_best_'+pred]=sum(delta)-mx
                    b['omit_worst_'+pred]=sum(delta)-mn
                    b['unstable_'+pred]=sum(int(q['extrapolate'])or int(r['extrapolate'])for q,r in zip(test,h))
                comparisons.append(b)
        ng+=len(v)
        allrows.extend(trial)
    print('validation visit rows',ng)
    summary('host_transfer',att);summary('host_cv_folds',allrows)
    summary('host_cv',out);summary('host_cv_contrast',comparisons)
def replay():
    g=rows('rec30','summary');v=rows('rec30','draws')
    ident='model setup group input'
    assert len(g)==72 and len(v)==511*len(g)
    data=group(v,ident);bound(g,'gap',1.1e-6);bound(g,'check',1.e-5)
    for r in g:
        y=data[tuple(r[k]for k in ident.split())]
        assert len(y)==len(set(x['draw']for x in y))==511
        assert abs(sum(int(z['passed'])*int(z['close'])for z in y)/511.-float(r['recover']))<1.e-8
        assert sum(float(z['power'])>float(z['peak'])+1.1e-6 for z in y)==0
        if r['setup']=='scan' and r['input']in ('joint','scan'):
            z=data[r['model'],'scan',r['group'],'orbit' if r['input']=='joint'else 'null']
            assert all(p['P']==q['P']and p['peak']==q['peak']for p,q in zip(y,z))
    summary('host_recovery',g)
    z=[]
    for key,x in labels(g,'model group input'):
        a,b=[next(r for r in x if r['setup']==k) for k in ('base','scan')]
        def flag(y):
            return {r['draw'] for r in data[tuple(y[k]for k in ident.split())]if r['passed']=='1'and r['close']=='1'}
        f=flag(a);h=flag(b)
        z.append(dict(**key,total=511,base=len(f),scan=len(h),both=len(f&h),lost=len(f-h),added=len(h-f),
                      base_hit=a['hit'],scan_hit=b['hit'],base_recovery=a['recover'],scan_recovery=b['recover']))
    summary('host_recovery_change',z)
if __name__=='__main__':compute();replay()
