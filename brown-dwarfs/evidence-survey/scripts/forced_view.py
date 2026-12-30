"""Exposure accounting and independent optical checks of J1316's clocks."""
from ground_view import *
from math import exp
import sys
H=S/'cold/ffi'
R=H/'forced'
def gather(base,p,count=None):
    a=sorted(base.glob(p+'*.csv'))
    if count is not None:assert len(a)==count,(p,len(a),count)
    assert a,p
    return [r for f in a for r in rd(f)]
def quantile(x,level):return np.percentile(x,level)
def close(a,b,eps=1.e-6):assert abs(float(a)-float(b))<eps,(a,b)
def series(r,k):return np.array([float(q[k])for q in r])
def audit():
    plan=rd(R/'plan.csv');unique(plan,'pid')
    lookup={r['pid']:r for r in plan}
    z={};records=[];tests=[]
    for j in range(1,12):
        raw=rd(R/f'part{j}.csv')
        for r in raw:
            pid=r['pid'];assert pid not in z and pid in lookup
            assert len(r['sha256'])==64 and int(r['bytes'])>3000
            q=lookup[pid]
            assert q['filtercode']==r['filter']and q['path']==r['path']
            z[pid]=r
        assert max(abs(series(raw,'wcs_s')))<.01
        path=R/f'force{j}'
        count=(len(raw)+3)//4
        checks=[];obs=0;fitted=0
        for i in range(count):
            a=rd(path/f'fit_part{j}_{i}.csv')
            b=rd(path/f'status_part{j}_{i}.csv')
            use={r['pid']for r in raw[i*4:i*4+4]}
            assert use=={r['pid']for r in a}=={r['pid']for r in b}
            unique(a,'pid site method mode');unique(b,'pid site')
            obs+=len(b);fitted+=len(a)
            checks.append([max(abs(series(a,k)))for k in ('response','leakage','inject')])
        a,b,c=np.max(checks,axis=0)
        assert max(a,b,c)<2.e-5
        tests.append(dict(batch=j,n=len(raw),arrays=count,candidates=obs,measurements=fitted,
                   response=a,leakage=b,inject=c,bytes=sum(int(r['bytes'])for r in raw),wcs=max(abs(series(raw,'wcs_s')))))
    assert len(z)==1273 and len(plan)==2458
    stats=gather(R,'stableOpt/status_',2)+rd(R/'fiveColors/status_zg.csv')
    unique(stats,'pid');assert set(z)=={r['pid']for r in stats}
    table={r['pid']:r for r in stats}
    for r in plan:
        p=r['pid'];here=p in z
        if int(r['on']):assert here,p
        t=table[p]if here else {}
        good=int(r['infobits'])<33554432
        if here:assert int(t['quality'])==int(good)
        records.append(dict(pid=p,field=r['field'],band=r['filtercode'],btjd=r['btjd'],p9=r['p9'],p14=r['p14'],
            p69=r['p69'],edge=r['edge'],inside=r['on'],catalog=r['in_cat'],quality=int(good),reduced=int(here),
            status=t.get('status',''),sha256=z[p]['sha256']if here else '',url=r['url']))
    counts=[]
    for lab,g in grouped(records,'band'):
        for quality in ('all','clean','flag'):
            a=[u for u in g if quality=='all'or int(u['quality'])==(quality=='clean')]
            q=[u for u in a if u['reduced']]
            def total(d,k):return sum(int(v[k])for v in d)
            counts.append(dict(**lab,quality=quality,planned=len(a),reduced=len(q),available=sum(r['status']=='ok'for r in q),
                catalog=total(q,'catalog'),inside=total(a,'inside'),checked=total(q,'inside'),p9=total(q,'p9'),p14=total(q,'p14'),p69=total(q,'p69')))
    assert sum(r['reduced']for r in records)==1273
    assert sum(int(q['inside'])for q in records)==49
    measurements=[];info=[]
    for band in ['zi','zr','zg']:
        src=R/('allRed'if band=='zr'else 'fiveColors')
        a=rd(src/f'flux_{band}.csv');b=rd(src/f'info_{band}.csv')
        if band!='zg':
            assert rd(src/f'status_{band}.csv')==rd(R/f'stableOpt/status_{band}.csv')
            ref=by(rd(R/f'stableOpt/info_{band}.csv'),'site variant')
            for r in b:
                v,=ref[(r['site'],r['variant'])]
                for k in ('used','trained','median','scatter','formal','typical'):close(r[k],v[k],1.e-7)
        unique(a,'pid site')
        for lab,g in grouped(a,'site'):
            x,=[r for r in b if r['variant']=='main'and r['site']==lab['site']]
            assert int(x['valid'])==len(g)and int(x['used'])==sum(not int(u['flagged'])for u in g)
            for r in g:
                q=lookup[r['pid']]
                assert q['filtercode']==band and int(r['flagged'])==(int(q['infobits'])>=33554432)
                assert float(r['sigma'])>0.
                close(r['btjd'],q['btjd'],.000001)
                if r['site']in 'BNM'and (int(r['on'])or r['site']=='B'):measurements.append(r)
        info+=b
    output('forced_inventory',records);output('forced_counts',counts);output('forced_checks',tests)
    output('forced_summary',info);output('forced_light',measurements)
def fixed():
    d=[];h=[]
    for tag in ('redFull','controlColor','firstColor'):
        for out,stem in [(d,'test'),(h,'events')]:
            out.extend(r for r in gather(R,tag+'/'+stem+'_')if tag=='redFull'or r['band']!='zr')
    unique(d,'site band clock variant test')
    unique(h,'site band clock variant test pid')
    check(d,'transfer',2.e-5)
    for r in d:
        assert int(r['n'])>int(r['total'])
        close(n(r,'depth')/n(r,'unc'),r['conservative'])
        for k in ('similar','flat'):
            if r.get(k+'_n','')and n(r,k+'_n')>0.:
                close(r[k+'_tail'],(1.+n(r,k+'_larger'))/(1.+n(r,k+'_n')))
    out=[r for r in h if r['variant']=='main'and r['test']=='default']
    output('forced_fixed',d)
    output('forced_visits',out)
def timing():
    d=gather(H,'tessLocal/',60)
    assert len(d)==180
    unique(d,'site clock spec noise')
    check(d,'error',1.e-6)
    for r in d:
        assert int(r['samples'])==8192 and max(n(r,k+'_test')for k in 'xyw')<.5
        for k in ('P','E','W','D','early_min','late_min'):
            assert min(np.diff([n(r,k+c)for c in ('05','16','50','84','95')]))>=0.
    output('forced_times',d)
    a=gather(R,'timeOptAll/value_',72)
    c=gather(R,'timeOptAll/coverage_')
    assert len(a)==900 and len(c)==3250
    cols='subject clock channel shape variant test noise'
    unique(a,cols+' band');unique(c,cols+' band pid')
    check(a,'check',1.e-5)
    for k,g in grouped(a,cols):
        assert len(g)==3
        i,r,w=[[q for q in g if q['band']==j][0]for j in ['zi','zr','joint']]
        for name in ('inside','weight','early','predicted_change'):
            close(n(i,name)+n(r,name),w[name])
        close(n(i,'rms')**2+n(r,'rms')**2,n(w,'rms')**2)
        for u in g:
            assert n(u,'total')==8192 and 0.<=n(u,'two')<=n(u,'one')<=1.
            for v in ('free','flux','half','three','six'):
                f='ln_'+v
                close(np.exp(min(600.,n(u,f))),u[f+'_factor'],1.e-5*max(1.,n(u,f+'_factor')))
                assert 1.-1.e-6<=n(u,f+'_ess')<=8192.0001
    for lab,g in grouped(c,cols+' band'):
        v,=[r for r in a if all(r[k]==u for k,u in lab.items())]
        close(sum(series(g,'hit')),v['inside'])
        close(sum(series(g,'mean')),v['weight'])
    output('forced_posterior',a);output('forced_coverage',c)
def leakage():
    t=gather(H,'edge/coeff_',6);assert len(t)==72
    unique(t,'sector variant')
    for k in ['check','xerr','yerr','injected','eps']:check(t,k,1.e-5)
    z=gather(H,'edge/edgeAll/test_',12)
    g=gather(H,'edge/edgeAll/sectors_',12)
    assert len(z)==440 and len(g)==6*len(z)
    key='key mode clock fit site prf fraction'
    unique(z,key);unique(g,key+' sector')
    for q in z:
        close(n(q,'loss')-n(q,'start'),q['delta'])
        if n(q,'fraction')==0.:close(q['delta'],0.)
    out=[]
    for lab,a in grouped(z,'key mode clock fit site fraction'):
        assert len(a)in (1,12)
        q=next(r for r in a if r['prf']=='0')
        for b in a:close(b['start'],q['start'])
        out.append(dict(**lab,profiles=len(a),loss=q['start'],error=q['error'],delta=q['delta'],fixed=q['fixed'],
                  smallest=min(series(a,'delta')),largest=max(series(a,'delta')),fit_loss=q['loss']))
    output('forced_leakage',out);output('forced_edge_sector',[v for v in g if v['prf']=='0'])
def phases():
    runs=[('phaseField',64),('phaseRobust',58),('phaseExact',36)]
    cols='key site variant test'
    obs=[];pool=[];names={};part={}
    for tag,count in runs:
        t=gather(R,tag+'/checks_',count)
        r=gather(R,tag+'/value_',count)
        unique(t,cols+' model subset');unique(r,cols)
        use=by(r,cols)
        assert len(t)==4*count
        verify(t);verify(t,'rank_exact','ge_exact')
        check(t,'check',2.e-5)
        for row in t:
            ids=tuple(row[k]for k in cols.split())
            k=ids+(row['model'],row['subset'])
            q,=use[ids]
            f='ln_free' if row['model']=='free'else 'ln_flux'
            close(q[f],row['exact'])
            assert n(row,'n')<=n(row,'shifts')and n(row,'shifts')==2047
            if tag=='phaseExact':
                close(row['score'],row['exact'],1.e-7)
                close(row['exact'],names[k]['exact'])
                close(row['p'],row['rank_exact'])
                row.update(initial_p=names[k]['p'],initial_delta=names[k]['change'])
            names[k]=row
            row.update(factor=np.exp(n(row,'exact')),posterior=q['free_depth'],sd=q['conditional_sd'])
            part[tag,k]=row
        obs+=t
    for tag,nt in [('phasePool',8),('phaseSelected',4)]:
        t=gather(R,tag+'/max_',nt)
        assert len(t)==nt*16
        verify(t,'p','same');verify(t,'any','other')
        for r in t:
            k=tuple(r[h]for h in (cols+' model').split())+('all',)
            u=part[r['source'],k]
            close(u['p'],r['p'])
            close(u['score'],r['observed'])
            assert n(r,'p')<=n(r,'any')
            if r['source']==names[k]['tag']:
                names[k].update(field_p=r['any'],field_best=r['winner'],field_score=r['score'])
        pool+=t
    unique(pool,'tag key site test model')
    keep=list(names.values())
    unique(keep,cols+' model subset')
    assert len(keep)==488
    output('forced_phases',keep)
    output('forced_field',pool)
    output('forced_shift_checks',[r for r in obs if r['tag']=='phaseExact'])
if __name__=='__main__':
    part=sys.argv[1:]or ['timing','fixed','leakage','phases','audit']
    for p in part:globals()[p]()
