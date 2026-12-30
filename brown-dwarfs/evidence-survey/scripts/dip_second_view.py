"""Compare the two J1316 ephemerides without choosing an epoch from ZTF."""
from reopen_view import *
from hashlib import sha256
from pathlib import Path
from itertools import product
def optical():
    a=rows('dipOpt/fits_*.csv',32)
    b=rows('dipOpt/events_*.csv',32)
    j=rows('dipOpt/joint_*.csv',32)
    key='site mode band clock shape'
    unique(a,key);unique(b,key+' cycle')
    unique(j,'site mode band')
    check(a,'check',2.e-6);check(a,'transfer',2.e-6)
    groups=by(b,key)
    for v in a:
        c=tuple(v[q]for q in key.split())
        h=groups[c]
        assert len(h)==int(v['events'])and sum(int(r['inside'])for r in h)==int(v['inside'])
        assert n(v,'worst')>=max(n(v,k)for k in ('hc','hc7','hc1','sigma'))
        check_equal(n(v,'zw'),n(v,'mag')/n(v,'worst'))
        check_equal(n(v,'power'),(n(v,'mag')/n(v,'sigma'))**2)
        check_equal(n(v,'max_share'),max(n(r,'share')for r in h))
        assert 0.<sum(n(r,'share')for r in h)<=1.+1.e-6
        for k in ('any','like'):
            if not v.get(k+'_n'):continue
            assert 0.<n(v,k+'_tail')<=1. and 0.<n(v,k+'_two')<=1.
            if n(v,'z')>=0.:assert n(v,k+'_tail')<=n(v,k+'_two')
            for q in ('tail','two'):
                count=n(v,k+'_'+q)*(1.+n(v,k+'_n'))
                check_equal(count,round(count))
        z=[n(t,'without')for t in h if t['without']!='']
        if z:check_equal(min(z),v['min_drop']);check_equal(max(z),v['max_drop'])
    d=by(a,key)
    for v in j:
        g=tuple(v[k]for k in ('site','mode','band'))
        x,y=[n(v,k)/n(v,'sd_'+k) for k in ('restored','earlier')]
        s=n(v,'cor');assert abs(s)<1.
        check_equal(v['energy'],(x*x+y*y-2.*s*x*y)/(1.-s*s))
        for l in ('restored','earlier'):
            p,=d[g+(l,'nominal')]
            assert n(p,'power')<=n(v,'energy')+1.e-6
    output('dip_catalog_fit',a);output('dip_catalog_events',b);output('dip_catalog_both',j)
    e=rd(S/'results/dip_other_external.csv')
    k=rd(S/'results/dip_other_timing.csv')
    assert len(e)==21 and len(k)==2028
    for v in e+k:
        if v['depth_mag']:check_equal(n(v,'z'),n(v,'depth_mag')/n(v,'err_mag'))
    z=rd(S/'results/dip_neighbor_source.csv')
    assert len(z)==2
    for v in z:
        path=S/'cold'/v['file']
        assert path.stat().st_size==int(v['bytes'])and sha256(path.read_bytes()).hexdigest()==v['sha256']
    w=[q for q in rd(S/'results/dip_neighbor_visits.csv')if q['name']=='new'and q['in_event']=='1'and q['band']=='zi']
    x=[q for q in rd(S/'results/dip_other_visits.csv')if q['site']=='B'and q['in_event']=='1'and q['band']=='zi']
    assert len(w)==len(x)==3 and {v['id']for v in w}=={v['id']for v in x}
def compare():
    a=rows('reopen/clockNext/events_*.csv',36)
    h=rd(S/'results/dip_other_windows.csv')
    coverage=rows('reopen/clockNext/visits_*.csv',10)
    points=rows('reopen/clockNext/product_*.csv')
    groups=by(h,'cycle')
    assert len(h)==18 and sum(int(v['total'])>0 for v in h)==14
    unique(a,'mode baseline shape cycle site condition')
    unique(coverage,'cycle source');unique(points,'cycle source site baseline')
    check(a,'injection',2.e-5);check(points,'check',1.e-6)
    assert len(a)==6*2*4*13*14,len(a)
    z=by(coverage,'cycle source')
    for r in points:
        y,=z[r['cycle'],r['source']]
        assert int(y['retain_'+r['baseline']])==int(r['strict'])
        check_equal(y['coverage'],r['used'])
        check_equal(n(r,'raw')-n(r,'offset'),r['loss'])
        check_equal(n(r,'error'),max(n(r,'control'),n(r,'white')))
    for r in a:
        v,=groups[r['cycle'],]
        check_equal(n(r,'loss'),n(r,'raw')-n(r,'median')-n(r,'subtracted'))
        check_equal(n(r,'sigma'),max(n(r,'control_rms'),n(r,'white')))
        check_equal(v['coverage'],r['used'])
        check_equal(v['total'],r['frames'])
        check_equal(v['previous'],r['old'])
    out=[];fore=[]
    for data,keys,src in [(a,'mode baseline shape site condition','allsky'),(points,'source baseline site','other')]:
        for labels,g in grouped(data,keys):
            lab={'mode':'catalogue','source':src,'shape':'box','condition':'raw',**labels}
            d=[dict(r,error=r.get('sigma',r.get('error'))) for r in g]
            keep=dict(all=lambda r:True,complete=lambda r:r.get('strict','1')=='1'and n(r,'used')>.74,
                early=lambda r:int(r['sector'])<40,middle=lambda r:40<int(r['sector'])<70,late=lambda r:int(r['sector'])>70,
                no15=lambda r:r['sector']!='15',no22=lambda r:r['sector']!='22',
                no76=lambda r:r['sector']!='76',no_overlap=lambda r:n(groups[r['cycle'],][0],'distance14')>6.)
            if src=='allsky':
                keep.update(previous=lambda r:n(groups[r['cycle'],][0],'fraction')>.74,restored=lambda r:n(groups[r['cycle'],][0],'fraction')<.2)
            for part,rule in keep.items():
                t=[r for r in d if rule(r)]
                if not t:continue
                y=summary(t);z=y['depth']/y['error'];p=y['depth']/y['within_sector']
                out.append(dict(**lab,part=part,**y,z=z,z_sector=p,positive=sum(n(u,'loss')>0. for u in t)))
            # These predictions still use a period selected across the
            # full series. They diagnose sign and depth consistency.
            for s in sorted(set(r['sector']for r in d)):
                tr=[r for r in d if r['sector']!=s]
                if not tr:continue
                te=[r for r in d if r['sector']==s]
                r=summary(tr);q=summary(te);x=max(r['depth'],0.)
                gain=(2.*x*q['depth']-x*x)/q['error']**2
                fore.append(dict(**lab,held=s,fit=x,loss=q['depth'],error=q['error'],gain=gain,n=q['events']))
    output('dip_second_events',a)
    output('dip_second_coverage',coverage)
    output('dip_second_products',points)
    output('dip_second_summary',out);output('dip_second_predictions',fore)
if __name__=='__main__':
    f={'optical':optical,'compare':compare}
    for name in sys.argv[1:]or f:f[name]()
