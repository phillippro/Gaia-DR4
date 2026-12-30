"""Check Gaia detector calibration, field nulls and independent shapes."""
from bright_view import *
from hashlib import sha256
from urllib.parse import urlparse,parse_qs
W='cold/windows/'
def geometry():
    g=read(W+'geometry_selection.csv');v=read(W+'geometry_visits.csv')
    s=group(v,'key')
    assert len(s)==20 and len(g)==21 and [r['key']for r in g if r['raw']=='0']==['a22']
    assert sum(int(t['discard'])for t in g)>0
    assert sum(int(t['affected'])for t in g)==0
    dropped=[];diff=[]
    for r in g:
        k=r['key'];a=s[k,];keep=[x for x in a if x['accepted']=='1']
        bad=[x for x in a if x['accepted']=='0']
        assert len(a)==int(r['raw'])and len(keep)==int(r['clean'])
        assert max(floats(keep,'span')or[0.])<=400.
        assert min(floats(bad,'span')or[1100.])>1000.
        assert not any(int(x['tier'])>=2 for x in bad)
        assert sum(floats(keep,'n'))==int(r['nccd'])
        assert sum(floats(a,'n'))==int(r['ccd'])
        t=dict(r,dropped=len(bad),kept_max=max(floats(keep,'span')or['']),drop_min=min(floats(bad,'span')or['']))
        diff.append(t)
        dropped+=bad
    assert len(dropped)==62
    summary('gaia_window_geometry',diff);summary('gaia_origin_exclusions',dropped)
def provenance(quiet=False):
    name='quiet'if quiet else 'psf'
    label='quiet_'if quiet else 'gaia_profile_'
    primary='epQuiet'if quiet else 'epMain'
    n=80 if quiet else 84
    s=read(W+name+'_stars.csv');q=read(W+name+'_retrieval.csv')
    a=read(W+name+'_calls.csv');p=read('cold/targets.csv')
    assert len(s)==len(q)==n and len(a)==(24 if quiet else 26)
    if quiet:
        assert all(float(t['ruwe'])<1.35 and t['ipd_frac_multi_peak']=='0' and t['unreliable_astrometry']=='false' for t in s)
        assert not set(t['source_id']for t in read(W+'psf_stars.csv'))&set(t['sid']for t in q)
    targets={r[k+'_id']for r in p for k in ('a','b')}
    assert not targets&set(t['sid']for t in q)
    b={t['source_id']:t for t in s}
    assert len(b)==n and set(b)=={r['sid']for r in q}
    for fileid,rows in group(q,'file').items():
        u=rows[0]
        f=D/'cold/data/windows'/u['file']
        assert f.stat().st_size==int(u['bytes'])
        assert sha256(f.read_bytes()).hexdigest()==u['sha256']
        chk=set(parse_qs(urlparse(u['url']).query)['ID'][0].split(','))
        assert chk==set(r['sid']for r in rows)
    if not quiet:assert sum(floats(q,'windows'))==48660 and sum(floats(q,'clean'))==6432
    else:print('Quiet comparison windows and visits',int(sum(floats(q,'windows'))),int(sum(floats(q,'clean'))))
    h=stack(W+primary+'/history*.csv')+([]if quiet else stack(W+'epAlt/history*.csv'))
    assert len(h)==(30 if quiet else 36)*21
    fit=[]
    for lab,g in labels(h,'tag code method fold'):
        assert len(g)==21
        u=next(t for t in g if t['step']=='0')
        v=next(t for t in g if t['step']=='20')
        assert float(v['spline_error'])<1.e-8 and float(v['gradient_error'])<1.e-6 and float(v['curve_error'])<5.e-4
        fit.append(dict(lab,initial=u['med'],**{x:v[x]for x in ('n','nuse','med','p90','med_snr','wt','spline_error','gradient_error','curve_error')}))
    summary(label+'training',fit)
    out=[];qc=stack(W+primary+'/qc_*csv')
    match={(z['field'],z['order']):z for z in s}
    lookup={r['sid']:r for r in q}
    assert len(qc)==2*(n+3)
    for r in qc:
        y=dict(r)
        if r['star']=='-1':
            assert r['fold']=='-1'
            y.update(subject='science')
        else:
            a=match[r['code'],r['star']]
            t=lookup[a['source_id']]
            assert r['nccds']==t['windows'] and int(r['fold'])==int(r['star'])%4
            y.update(subject='comparison')
            for j in ('source_id','dcol','dmag','distance','ruwe','ipd_frac_multi_peak','ipd_gof_harmonic_amplitude','unreliable_astrometry'):
                y[j]=a[j]
        out.append(y)
    summary(label+'holdouts',out)
def allroll():
    v=stack(W+'roll/roll*.csv')
    assert len(v)==2*(114+204),len(v)
    a=group(v,'code method setup side case star')
    assert len(a)==len(v)
    main=[r for r in v if r['case']=='widthMain']
    out=[]
    for mode,m in labels(main,'setup'):
        assert len(m)==34
        for key in ('angle','drift'):
            g=sorted((r for r in m if r['good']=='1'),key=lambda r:float(r[key]),reverse=True)
            for rank,r in enumerate(g,1):
                k=dict(key=r['code'],**mode,test=key,n=r['n'],nfit=len(g),rank=rank,delta=r[key],fraction=r[key+'_fraction'],
                        ref_pa=r['ref_pa'],early_pa=r['early_pa'],late_pa=r['late_pa'],ref_amp=r['ref_amp'])
                for stat in ('night','night_unit','block','block_unit'):
                    if r.get(key+'_'+stat):
                        x=float(r[key+'_'+stat]);k[stat]=x;k[stat+'_34']=min(1.,34*x)
                out.append(k)
    assert max(floats(main,'n'))>80
    summary('gaia_width_search',out)
    summary('gaia_width_checks',[r for r in v if r['case'].startswith('width')or r['case']=='hostCompare'])
    compare=[];allstars=[]
    for lab,g in labels([r for r in v if r['case']=='epMain'and r['side']=='all'],'setup method code'):
        star,=[q for q in g if q['star']=='-1'];assert star['good']=='1'
        other=[q for q in g if q['star']!='-1'and q['good']=='1']
        assert len(g)==(21 if lab['code']=='A34'else 33)
        meta=read('results/gaia_profile_holdouts.csv')
        q={x['star']:x for x in meta if x['method']==lab['method'] and x['code']==lab['code']}
        assert all(x['fold']==q[x['star']]['fold']for x in g)
        for x in g:
            allstars.append(dict(**x,source_id=q[x['star']].get('source_id',''),score=q[x['star']]['median_score']))
        for test in ('angle','drift'):
            z=dict(**lab,test=test,total=len(g)-1,used=len(other),n=star['n'],delta=star[test],
                fraction=star[test+'_fraction'],early=star['early_pa'],ref=star['ref_pa'],late=star['late_pa'],
                night=star[test+'_night'],night_unit=star[test+'_night_unit'],block=star[test+'_block'],block_unit=star[test+'_block_unit'])
            for col,label in [(test,'raw'),(test+'_fraction','relative')]:
                f=floats(other,col)
                z[label+'_higher']=sum(a>=float(star[col])for a in f)
                z[label+'_max']=max(f)
                z[label+'_rank']=1+z[label+'_higher']
            compare.append(z)
    summary('gaia_profile_ranks',compare);summary('gaia_profile_comparisons',allstars)
    summary('gaia_profile_orientation',[r for r in v if r['case'].startswith('ep')and r['star']=='-1'])
def widths():
    d=[]
    for folder in ('widthHost','widthMain','widthSplit','hostCompare'):
        a=stack(W+folder+'/width*csv')
        for lab,g in labels(a,'key method'):
            h=dict(case=folder,**lab,n=len(g),ccd=sum(floats(g,'n')),weak=sum(floats(g,'weak')),bound=sum(floats(g,'bound')),
                    motion=max(floats(g,'step_p')),deriv=max(floats(g,'check')))
            assert h['deriv']<1.e-5 and len(g)==len({r['tid']for r in g})
            join(h,g,'width err beta shift n')
            d.append(h)
    assert len(d)==114
    summary('gaia_width_audit',d)
if __name__=='__main__':
    geometry();provenance();widths()
    if '--early'not in sys.argv:allroll()

