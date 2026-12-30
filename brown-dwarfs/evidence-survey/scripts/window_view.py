"""Audit Gaia windows, visits and image-based competing explanations.

Never multiply likelihoods based on the same Gaia samples. The published
19.357-day frequency is selected in this data. All its fixed-frequency
tail probabilities are therefore consistency checks only.
"""
from bright_view import *
W='cold/windows/'
def joins():
    # Verify every source and every transit join independently.
    v=read(W+'visits.csv');cc=read(W+'strips.csv')
    x=read(W+'index.csv')
    assert len(x)==35 and len(v)==2259 and len(cc)==19620
    V=group(v,'key body');a=group(cc,'key body transit_id')
    assert len(a)==len(v)==len(group(v,'key body transit_id'))
    A=[]
    for r in x:
        k=r['key'];u=r['body'];g=V[k,u]
        c=[z for f in g for z in a[k,u,f['transit_id']]]
        assert len(c)==int(r['accepted_ccd'])and len(g)==int(r['n'])
        assert r['n']==r['img']==r['ccd']==r['pho']
        assert all(len(a[k,u,t['transit_id']])==int(t['n'])for t in g)
        # Compare directly with the retained raw astrometric reduction.
        rr={f['transit_id']:f for f in read(f'cold/input/{k}.csv') if f['body']==u and f['mode']=='standard'}
        assert set(rr)=={t['transit_id']for t in g}
        h=dict(r)
        for j in ['bp','rp']:
            h[j+'_includes_A']=sum(int(q.get(j+'_untreated_contaminating_A')or 0)for q in g)
        h['max_rotation']=max(floats(g,'rotation_check'))
        h['same_phot_flags']=sum(floats(g,'phot_flags_same'))
        h['unique_ccd']=len(set((r['j'],r['transit_id'])for r in c))
        assert h['unique_ccd']==len(c) and h['max_rotation']<.002
        join(h,g,'sky shear ac_rate g_clean g_sigma')
        A.append(h)
    assert sum(int(v['accepted_ccd'])for v in x if v['body']=='B')==18940
    summary('gaia_window_index',A)
    g=V['w27','B'];z=[]
    for r in g:
        d=dict(r)
        # Never confuse a prediction in the BP/RP band with measured G.
        c=a['w27','B',r['transit_id']]
        join(d,c,'offset err shear')
        z.append(d)
    summary('hd164507_windows',z)
def panel():
    c=stack(W+'allCheck/fit_*.csv')
    assert len(group(c,'key'))==33
    assert len(c)==len(group(c,'key test')) and max(floats(c,'rule'))<1.e-5
    assert max(abs(float(r['chi'])-float(r['unadjusted']))for r in c if r['kind']!='adjust')<1.e-6
    v=stack(W+'allCheck/compare_*.csv')
    b=stack(W+'fluxMain/flux_*.csv')
    M=[]
    for path in sorted(D.glob(W+'fluxMain/motion_w*.csv')):
        for r in read(path):
            assert r['key']==path.stem[-3:]
            M.append(r)
    assert len(group(b,'key'))==34 and len(group(M,'key'))==33
    assert max(floats(b,'check'))<1.e-6 and max(floats(b,'wild'))<=1.
    # The pilot before compression used all sample columns.
    for p,q,ix,cols in [('pilot/fit_w27.csv',c,'test','axis chi jitter best logZ100'),
                        ('fluxCheck/flux_w27.csv',b,'body label field','amp wild p F'),
                        ('fluxCheck/motion_w27.csv',M,'model band','scale p')]:
        lookup=group([r for r in q if r['key']=='w27'],ix)
        for r in read(W+p):
            z,=lookup[tuple(r[k]for k in ix.split())]
            assert all(abs(float(z[t])-float(r[t]))<1.e-5 for t in cols.split())
    for n,r in [('gaia_detector_splits',c),('gaia_detector_contrast',v),('gaia_flux_clock',b),('gaia_flux_displacement',M)]:
        summary(n,r)
    by=group(c,'key test')
    rows=[]
    for k,u in sorted(names().items()):
        r=dict(key=k,name=u['name'],science=int(k!='w30'),n=int(next(v['n']for v in read(W+'index.csv')if v['key']==k and v['body']=='B')))
        for case in 'core first last both_XP K35 g_motion background detector combined'.split():
            t=by.get((k,case))
            if not t:continue
            for j in 'n axis chi best best_gain logZ100'.split():r[case+'_'+j]=t[0][j]
        for field in ('0','1'):
            for label in 'g_clean g_flux sky rim shear ipd'.split():
                g=[x for x in b if x['key']==k and x['body']=='B' and x['field']==field and x['label']==label]
                if g:
                    for tag in 'amp wild'.split():r[label+'_'+field+'_'+tag]=g[0][tag]
        rows.append(r)
    assert 'core_n'not in rows[1]
    summary('gaia_detector_panel',rows)
def variable():
    d=stack(W+'vimMain/vim*.csv');x=[]
    assert len(d)==864
    for ix,g in labels(d,'key mode sd lo hi'):
        assert len(g)==6==len(set(v['seed']for v in g))
        h=dict(**ix,runs=len(g),draws=sum(floats(g,'n')),min_ess=min(floats(g,'ess')),
             max_weight=max(floats(g,'wmax')),qr=max(floats(g,'check')),quad=max(floats(g,'quad')),
             scatter=rms(g,'vim'),p_error=max(map(abs,floats(g,'prior'))))
        assert h['qr']<2.e-6 and h['quad']<5.e-5
        for k in ('photo','vim','sky_only'):h[k]=avg(g,k)
        stats(h,g,'free100 free025 fixed nsky nflux sky_nuisance light_nuisance')
        quant(h,g,'amp lever axis min_sep')
        h['link']=h['vim']-h['photo'];h['vs_free']=h['link']-h['free100']
        h['vs_unlinked']=h['link']-h['sky_only']
        h['caution']=int(h['min_ess']<200 or h['max_weight']>.03 or h['scatter']>.1)
        x.append(h)
    summary('hd164507_vim',x)
    a=stack(W+'shapeMain/summary*csv')
    assert len(a)==120==len(group(a,'band test kind'))
    assert max(floats(a,'validation'))<1.e-4 and max(floats(a,'deriv'))<1.e-6
    summary('hd164507_remeasured',a)
def scene():
    raw=stack(W+'scene*/raw_*.csv')
    tab=stack(W+'odds*/scene_*.csv')
    positions=stack(W+'trace*/position*.csv')
    deletions=stack(W+'trace*/deletion*.csv')
    assert len(raw)==43==len(group(raw,'case steps'))
    assert len(tab)==350==len(group(tab,'case steps level lo hi'))
    assert len(positions)==78 and len(deletions)==533
    assert max(floats(raw,'check'))<1.e-7 and max(floats(raw,'white_error'))<1.e-7
    assert max(floats(deletions,'test'))<1.e-4
    assert max(floats(tab,'check'))<1.e-6
    cases=group(raw,'case steps')
    full=[r for r in tab if float(r['lo'])==.5 and float(r['hi'])==400.]
    L=group(full,'case steps level')
    pos=group(positions,'case tag')
    rows=[];tests=[]
    for row,g in labels(full,'case'):
        k=row['case']
        f=max(g,key=lambda t:(int(t['steps']),int(t['level'])))
        v=cases[k,f['steps']][0]
        q=dict(**f)
        for c in 'n_strip n_scan rank chi_per_df amp G free sky photo free_after_photo small_after_photo injection injected_light'.split():q[c]=v[c]
        q['source_on_sky']=float(q['variable_S'])-float(q['fixed_S'])
        q['sky_on_fixed']=float(q['fixed_S'])-float(q['fixed'])
        q['source_on_both']=float(q['variable_SP'])-float(q['fixed_SP'])
        # Trace grid is always 80 x 96. Test internal agreement using
        # precisely the same flux quadrature and spatial nodes.
        for lab,ref in [('constant','fixed'),('variable','variable')]:
            z,=pos[k,lab]
            a,=L[k,'80','1']
            assert abs(float(z['logz'])-float(a[ref]))<1.e-6
            for t in 'mode_sep mode_PA sep05 sep50 sep95 fitF fitAmp sky_spectral'.split():q[lab+'_'+t]=z[t]
        rows.append(q)
        for t in g:
            if t==f:continue
            b=dict(**row,reference_steps=f['steps'],reference_level=f['level'],steps=t['steps'],level=t['level'])
            for name in 'fixed variable source fixed_S variable_S fixed_SP variable_SP'.split():b[name]=float(t[name])-float(f[name])
            tests.append(b)
    checks=[]
    for row,g in labels(deletions,'version'):
        for kind in 'mod static'.split():
            mx=max(g,key=lambda z:abs(float(z['pred_'+kind])))
            row0=dict(**row,term=kind,n=len(g),transit_id=mx['transit_id'],index=mx['i'],
              predictive=mx['pred_'+kind],static=mx['train_constant'],variable=mx['train_var'],after_mod=mx['train_mod'],
              flags=mx['shear'],angle=mx['theta'],proj=mx['projection'],cross=mx['cross'])
            join(row0,g,'train_constant train_mod pred_static pred_mod axis sky_gain')
            checks.append(row0)
    summary('hd164507_two_sources',rows)
    summary('hd164507_scene_grid',tests)
    summary('hd164507_scene_regions',tab)
    summary('hd164507_light_position',positions)
    summary('hd164507_leverage',checks)
    summary('hd164507_deletions',deletions)
def shapes():
    a=stack(W+'sMain/shape*.csv');b=stack(W+'sExtra/shape*.csv')
    assert len(a)==68*6 and len(b)==38*6
    x=a+b
    s=[]
    for ix,g in labels(x,'key model even'):
        assert len(g)==3 and len(set(t['trial']for t in g))==3
        h={v['trial']:v for v in g}
        q=h['weighted'];u=h['stable'];r=h['reference']
        assert float(q['check'])<1.e-6 and float(u['signal'])>=float(q['signal'])-1.e-5
        assert float(u['pscan'])==float(q['pscan'])
        t=dict(**ix)
        for k in 'n nccd lights h nuisance dof reduced w beta blocks nsim seed step grid critical pscan'.split():
            if k in q:t[k]=q[k]
        for z,data in [('peak',q),('rank',u),('ref',r)]:
            for k in 'sep PA E N chi_gain signal f ef ef_white maxshare fit0 fitamp delta'.split():t[z+'_'+k]=data[k]
        s.append(t)
    assert len(s)==212
    # Only explicit strip selectors may change the strip count.
    for t in s:
        if t['model']in ('field_elastic','field_elastic_robust'):
            ref=next(v for v in s if v['model']=='field'and v['key']==t['key']and v['even']==t['even'])
            assert (ref['nccd'],ref['n'])==(t['nccd'],t['n'])
    summary('gaia_profile_scan',s)
if __name__=='__main__':
    joins();variable();scene()
    if '--base'not in sys.argv:panel()
    if '--full'in sys.argv:shapes()
