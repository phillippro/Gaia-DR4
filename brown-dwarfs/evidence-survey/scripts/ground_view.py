"""Reduce the three wide fields without mixing reused observations."""
from dip_view import *
from math import hypot,atan2
from hashlib import sha256
def n(r,k):return float(r[k])
def verify(p,k='p',h='ge',count='n'):
    for r in p:assert abs(n(r,k)-(1.+n(r,h))/(1.+n(r,count)))<1.e-10,r
def unique(g,c):assert len(grouped(g,c))==len(g),c
def by(g,keys):
    cols=keys.split()
    return {tuple(k[c] for c in cols):z for k,z in grouped(g,keys)}
def receipt():
    x=[]
    for tag,count in [('ground',11),('reference',14)]:
        data=rd(F/(tag+'_sources.csv'));assert len(data)==count
        for r in data:
            f=S/'cold/data/field/other'/r['file']
            assert f.stat().st_size==int(r['bytes'])and sha256(f.read_bytes()).hexdigest()==r['sha256']
            if n(r,'n'):assert n(r,'max_bjd')<.2 and n(r,'included_spread')<1.5
            x.append(dict(setup=tag,**r))
    unique(x,'id')
    output('optical_sources',x)
    y=rd(F/'reference_coverage.csv');assert len(y)==23
    check(y,'max_dt',1.)
    v=rd(F/'clock_input.csv');assert len(v)==18 and sum(n(r,'n')for r in v)==2175
    check(v,'clock_s',.002);check(v,'diff',.005)
    output('optical_references',y)
    output('optical_gaia_input',v)
def ztf():
    allpeaks=[];allcal=[];info=[];bins=[];compact=[]
    for code,N in [('ztMain',7),('ztMore',2),('ztContrast',18),('ztField',45),('ztLunar',18),('ztPair',12)]:
        for f in sorted((F/code).glob('power_*.csv')):
            data=rd(f)
            suffix=f.name.split('_',1)[-1]
            v=rd(f.with_name('filters_'+suffix))
            r=data[0]
            k=r['key']+r['site']
            assert r['label']=='peak1'and int(r['n'])==sum(int(h['n'])for h in v)
            check(data,'matrix',2.e-6);check(data,'check',1.e-6)
            lab=dict(tag=code,star=k,mode=r['method'],band=r['selection'])
            c=f.with_name('cal_'+suffix)
            detail=dict(**lab,n=r['n'],span=r['span'],P=r['period'],power=r['power'],
               phase=((n(r,'phase_max')-(2500.-n(r,'epoch'))/n(r,'period')+.5)%1.)-.5,
               amp=r['amplitude'],unc=r['se'],holdout=r['holdout'],training='blind')
            if c.exists():
                z=rd(c);verify(z)
                global0=[q for q in z if q['trial']=='global']
                assert len(global0)==2
                for q in global0:
                    assert n(q,'power')<=n(r,'power')+.02
                    t=str(int(n(q,'scheme')))
                    detail['p'+t]=q['p'];detail['n'+t]=q['n']
                for q in z:allcal.append(dict(tag=code,star=k,**q))
            else:assert code=='ztContrast'
            for x in data:
                if x['harmonics']!='1':continue
                if x['label'].startswith('peak') and int(x['label'][4:])>3:continue
                f0=1./n(x,'period')
                t=((n(x,'phase_max')-(2500.-n(x,'epoch'))*f0+.5)%1.)-.5
                assert abs(hypot(n(x,'cos'),n(x,'sin'))-n(x,'amplitude'))<1.e-7
                allpeaks.append(dict(tag=code,star=k,t2500=t,**x))
            compact.append(detail)
            info.extend(dict(tag=code,star=k,**u)for u in v)
    assert len(compact)==102 and sum('p1'in t for t in compact)==84
    unique(compact,'star mode')
    output('optical_blind',compact);output('optical_calibration',allcal)
    output('optical_periods',allpeaks);output('optical_filters',info)
def seasons():
    d=rows('seasons/seasons_*.csv',18);assert len(d)==1314
    unique(d,'star mode label scheme part trial')
    check(d,'err_score',1.e-5)
    base=rows('seasons/fixed_*.csv',18)
    band=rows('seasons/colours_*.csv',18)
    t=[]
    for lab,g in grouped(d,'star mode label scheme trial'):
        for r in g:
            assert abs((n(r,'test_phase')-n(r,'train_phase')-n(r,'delta')+.5)%1.-.5)<1.e-7
            assert n(r,'gain')<=n(r,'test_power')+1.e-6
            if r['trial']=='fixed':assert abs(n(r,'delta_cycles'))<1.e-6
        t.append(dict(**lab,n=len(g),positive=sum(n(r,'gain')>0 for r in g),
             within=sum(abs(n(r,'delta_cycles'))<1. for r in g),gain=sum(n(r,'gain')for r in g),
             min_gain=min(n(r,'gain')for r in g),max_gain=max(n(r,'gain')for r in g),
             median_offset=np.median([abs(n(r,'delta'))for r in g])))
    for f,v in [('amplitude',base),('yearly',t),('folds',d),('colour',band)]:output('optical_'+f,v)
def other():
    rows0=[];scores=[];details=[];bins=[]
    for tag,size in [('ffScene',28),('ffChange',30),('ffAper',10)]:
        for i in range(size):
            def read(q):return rd(F/tag/f'{q}_{i}.csv')
            b=read('tests');u=read('segments');v=read('cal');c,=read('check')
            assert len(v)==4*len(b) and len(u)==int(c['sectors'])*len(b)
            check(v,'check',1.e-5)
            check([c],'fft',1.e-6);check([c],'metric',2.e-6)
            verify(v);verify(v,'joint','all_ge')
            for x in b:
                h=[r for r in u if r['label']==x['label']]
                assert abs(sum(n(r,'gain')for r in h)-n(x,'power'))<1.e-5
                assert abs(sum(n(r,'test')for r in h)-n(x,'holdout'))<1.e-5
                m=dict(tag=tag,id=i,**x)
                for r in v:
                    if r['label']!=x['label']:continue
                    assert n(r,'joint')>=n(r,'p')
                    if r['trial']=='fixed':assert abs(n(r,'power')-n(x,'power'))<1.e-5
                    k=r['trial']+('_long'if n(r,'scheme')>1.else '_short')
                    m[k]=r['p'];m['family_'+k]=r['joint']
                rows0.append(m)
            scores.append(dict(tag=tag,id=i,**c))
            bins.extend(dict(tag=tag,id=i,**x)for x in u)
            details.extend(dict(tag=tag,id=i,**x)for x in v)
    output('optical_tess',rows0);output('optical_tess_segments',bins)
    output('optical_tess_checks',scores);output('optical_tess_null',details)
    data=rows('gClocks/signal_*.csv',18);assert len(data)==960
    check(data,'check',1.e-6)
    for r in data:
        assert int(r['n'])==8191 and n(r,'p')<=n(r,'family') and n(r,'window')<=n(r,'any_window')
        assert n(r,'power')<=n(r,'local')+1.e-6
        assert abs(hypot(n(r,'cos'),n(r,'sin'))-n(r,'amplitude'))<1.e-10
    output('optical_gaia',data)
    x=rows('mapping/coherent/*.csv',18);assert len(x)==144
    check(x,'check',1.e-5)
    for label,h in grouped(x,'source method model name scheme'):
        assert len(h)==4 and set(r['site']for r in h)==set('ABCD')
        assert abs(sum(n(r,'win')for r in h)-1.)<.001
        for r in h:
            assert abs(n(r,'score')-max(n(k,'score')for k in h if r!=k)-n(r,'gap'))<1.e-5
    output('optical_maps',x)
if __name__=='__main__':
    receipt();ztf();seasons();other()
