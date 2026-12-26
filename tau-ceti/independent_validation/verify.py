"""Integrity and regression checks for the independent τ Ceti study.

Run with regular Python. This is read-only and needs neither the network,
TeX nor a separately installed copy of ExoFit.
"""
from study import *
from packets import validate
from correct import correct
from collections import Counter
import csv,hashlib

def one(df,**match):
    for k,v in match.items():df=df[df[k]==v]
    assert len(df)==1,match
    return df.iloc[0]

def inputs():
    lock()
    for f in ['cap','brightness','outer']:
        for line in (ROOT/'checks'/(f+'_lock.sha256')).read_text().splitlines():
            h,n=line.split()
            assert digest(ROOT/n)==h,n
    assert validate(decode='--quick' not in sys.argv)==(28,203)
    r=meta('mirror',ROOT/'checks')
    assert r['disagreements']=={} and r['typed_cells']==79*37 and r['usable_visits']==59
    assert r['groups']==30 and r['ccd']==522 and max(r['typed_change_uas'].values())==0
    assert max(r['csv_decimal_change_uas'].values())<.008
    for k in ('esa','nadc'):
        assert digest(ROOT/'mirror'/(k+'_tau.csv'))==r[k+'_sha256']
    q=meta('rv_hashes',I)
    assert digest(ROOT/'raw/lick_public.tsv')==q['stripped_table_sha256'] and q['disagreeing_records']==0
    assert digest(I/'tau_lick.tsv')==q['binned_input_sha256']
    seen=set(table('stellar',ROOT/'training/inputs').source_id)|{TAU,BETA}
    for d,k,n,used in [('observation','roster',48,33),('outer','outer_roster',101,66),
                       ('brightness','brightness_roster',55,49),('captest','captest_roster',61,51)]:
        a=table('roster',ROOT/d)
        b=table(k)
        assert len(a)==a.source_id.nunique()==n and seen.isdisjoint(a.source_id)
        assert (a.status=='included').sum()==used and set(a.source_id)==set(b.source_id)
        assert a.set_index('source_id').status.to_dict()==b.set_index('source_id').status.to_dict()
        seen.update(a.source_id)
    print('Plans, archive hashes, target identity and all 265 candidate rows checked.')

def validate_visits():
    x=table('comparison_stars')
    v=table('comparison_visits')
    u=table('correction_input')
    z=x[x.method=='median']
    assert len(u)==20242 and len(v)==2*len(u)
    assert len(x)==568 and len(z)==z.source_id.nunique()==z.hip_id.nunique()==284
    assert z.groups.sum()==10459 and z.ccd.sum()==177539
    assert Counter(z.tier)==dict(target=1,positive=1,orbit=55,caution=80,screened=139,screened_RV=8)
    assert Counter(z.batch)==dict(train=58,original=25,adjacent=33,outer=66,
                                  brightness=49,captest=51,target=1,positive=1)
    assert (z.loc[z.tier=='screened_RV','gain']>0).sum()==7
    close(z.loc[z.tier=='screened_RV','gain'].median(),22.94,.01)
    assert not u.duplicated(['source_id','transit_id']).any()
    assert not v.duplicated(['method','source_id','transit_id']).any()
    cfg=meta('calibration',I)
    training=set(cfg['training_source_ids'])
    assert training==set(z.loc[z.batch=='train','source_id'])==set(cfg['omissions'])
    assert TAU not in training and BETA not in training
    assert (x.n_train==58-x.batch.eq('train').astype(int)).all()
    assert one(z,batch='target').source_id==TAU and one(z,batch='positive').source_id==BETA
    with (O/'correction_input.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
    for method in METHODS:
        w=v[v.method==method].reset_index(drop=True)
        zz=x.loc[x.method==method].set_index('source_id')
        assert u[['source_id','transit_id']].equals(w[['source_id','transit_id']])
        assert w.groupby('source_id').size().to_dict()==zz.visits.to_dict()
        assert w.groupby('source_id').group.nunique().to_dict()==zz.groups.to_dict()
        close(w.raw,u[method])
        close(w.corrected,w.raw-w.bias)
        for mode,column in [('frozen','bias'),('capped','capped_bias')]:
            got=[correct(a,cfg,method,mode) for a in rows]
            pred=np.array([float(d['bias_uas']) for d in got])
            close(pred,w[column],1.e-7)
            close([float(d['add_to_al_uas']) for d in got],-pred,1.e-10)
            close([float(d['corrected_uas']) for d in got],w.raw-pred,1.e-7)
            assert all(d['calibration_stars']==58-int(d['source_id'] in training) for d in got)
        for model in ('raw','old','visits','capped'):
            cv=np.sqrt((w['held_'+model]**2).groupby(w.source_id).mean())
            close(cv.loc[zz.index],zz['cv_'+model])
        t=table('tau_ceti_corrections')
        tau=w[w.source_id==TAU]
        close(t[method+'_bias_uas'],tau.bias)
        close(t[method+'_corrected_uas'],tau.corrected)
        close(tau.bias,tau.capped_bias)
    for bad in [dict(rows[0],fov='4'),dict(rows[0],source_id='1.13e+18'),dict(rows[0],zeta='nan'),
                correct(rows[0],cfg),dict(rows[0],row='0')]:
        try:correct(bad,cfg)
        except ValueError:pass
        else:raise AssertionError('Invalid or already corrected row was accepted')
    print('All 20,242 visits agree with both correction modes and reductions. Omission fits and signed outputs checked.')

def bright():
    z=table('comparison_stars').query("method=='median'")
    for batch,n,better,delta,raw,after in [('original',25,22,22.423,None,None),
                ('adjacent',33,24,17.22729,16,5),('outer',66,43,16.50908,20,4)]:
        a=z[z.batch==batch]
        assert len(a)==n and (a.gain>0).sum()==better
        close(a.gain.median(),delta,.001)
        if raw is not None:
            assert sum(abs(a.peak_raw-Y)<=30)==raw and sum(abs(a.peak_visits-Y)<=30)==after
    a=z[z.batch=='adjacent']
    decision=meta('decision')
    assert decision['support_pooled'] and (a.annual>0).sum()==27
    close(a.annual.median(),decision['contrast'])
    assert 13<decision['contrast_interval'][0]<14
    assert not meta('outer_decision')['support_interaction']
    alt=one(table('outer_summary'),method='median',sample='all',reference='visits',model='interaction')
    assert alt.lo<0<alt.hi
    for phase in ['brightness','captest']:
        q=table(phase+'_signals')
        assert (q.trials==512).all()
        assert not q.duplicated(['source_id','method','model']).any()
        assert (q.near30==(abs(q.peak-Y)<=30)).all()
        for r in table(phase+'_report').itertuples():
            u=q[q.method==r.method]
            if r.sample!='all':u=u[(u.side==r.sample)|(u.tier==r.sample)]
            a,b=[u[u.model==k].set_index('source_id').sort_index() for k in [r.reference,r.model]]
            assert a.index.equals(b.index) and len(a)==r.n
            close((a.cv-b.cv).median(),r.median)
            assert r.positive==(a.cv>b.cv).sum() and r.hits_before==a.hits.sum() and r.hits_after==b.hits.sum()
            assert r.introduced==sum(b.near30&~a.near30) and r.removed==sum(a.near30&~b.near30)
            assert r.near30==sum(b.near30) and r.raw_peak_count==sum(a.near30)
            close(r.change,(b.hits.sum()-a.hits.sum())/r.trials)
    assert not any(r['support'] for r in meta('brightness_decision').values())
    b=table('brightness_report')
    lin=one(b,method='median',sample='faint',reference='raw',model='visits')
    assert (lin.n,lin.raw_peak_count,lin.near30,lin.introduced)==(40,3,21,18)
    k=table('captest_report')
    def get(tag='all',m='median'):return one(k,sample=tag,method=m,reference='raw',model='capped')
    a=get()
    assert (a.n,a.positive,a.raw_peak_count,a.near30,a.trials,a.hits_before,a.hits_after)==(51,43,12,13,26112,19624,19500)
    decision=meta('captest_decision')
    conditions=dict(adequate=a.n>=20 and min(get('blue').n,get('red').n)>=5,positive=a.lo>0,
        both_colours=min(get('blue')['median'],get('red')['median'])>=0,
        weighted=get('all','weighted')['median']>=0,recovery=a.change>=-.02,year=a.near30<=a.raw_peak_count)
    assert decision['conditions']==conditions and not decision['support'] and not all(conditions.values())
    print('Confirmed the two colour studies, two magnitude tests, paired recovery counts and adoption decisions.')


def hosts():
    f=table('host_refits')
    assert f.source_id.nunique()==124 and len(f)==124*5*2 and not f.duplicated(['source_id','method','model']).any()
    assert set(f.batch)=={'adjacent','outer','original'} and {TAU,BETA}.isdisjoint(f.source_id)
    assert set(f.source_id).isdisjoint(meta('calibration',I)['training_source_ids'])
    z=f.pivot(index=['source_id','method','tier','batch'],columns='model',values='cv').reset_index()
    for r in table('host_strata').itertuples():
        a=z[z.method==r.method]
        if r.sample=='new':a=a[a.batch!='original']
        if r.sample=='original':a=a[a.batch=='original']
        if r.tier!='all':a=a[a.tier==r.tier]
        g=(a[r.reference]-a[r.model])
        assert len(a)==r.n and sum(g>0)==r.positive
        close(g.median(),r.median)
    z=table('host_tau')
    assert z[z.method=='median'].set_index('model').n_train.to_dict()==dict(old=58,visits=58,drop_orbits=48,screened_visits=31,orbit_visits=58)
    q=one(z,method='median',model='screened_visits')
    assert q.gain_lo<0<q.gain<q.gain_hi
    assert one(z,method='weighted',model='screened_visits').gain<0
    assert one(z,method='median',model='orbit_visits').templates==8
    print('All 168 stratified comparisons reconstructed and four training policies checked.')

def signal():
    e=table('exofit_summary')
    d=table('tau_checks')
    g=one(table('tau_geometry'),fit='base',days=385.2)
    close([g.parallax_fraction,g.shape_lost_fraction],[.911872331,.425503287],1.e-7)
    for m in METHODS:
        a=one(e,method=m)
        t=one(d,method=m,fit='base',model='visits')
        assert a.comparison_max_uas<3.e-6 and a.n==t.n==59 and a.groups==30
        close([t.cv5,t.cv9,t.signed_radius,t.alpha],[a.cv5_uas,a.cv9_uas,a.scale_uas,1000*a.alpha],4.e-6)
        assert t.gain<0 and t.cv5<t.cv_590
        s=table('host_tau')
        q=one(s,method=m,model='visits')
        close([q.cv5,q.cv9,q.signed],[t.cv5,t.cv9,t.signed_radius])
        f=one(table('endpoint_ranks'),method=m,model='visits',frame='none',sample='all')
        assert f.n==80 and f.at_least==(21 if m=='median' else 59)
    sim=table('tau_simulations')
    raw=table('tau_draws')
    for row in sim.query("model=='visits' and grid==842").itertuples():
        u=raw[(raw.method==row.method)&(raw.injected==row.injected)]
        assert len(u)==row.trials==10000
        close([np.mean(u.fixed>=row.fixed),np.mean(u.peak_power>=row.max_power),
               np.mean(np.abs(u.days/385.2-1)<=.02),np.mean(np.abs(u.days-Y)<=30)],
              [row.fixed_ge,row.max_ge,row.freq_385,row.year30])
    t=one(sim,method='median',model='visits',grid=842,injected=0)
    close([t.fixed_ge,t.max_ge],[.2111,.3763])
    assert one(sim,method='median',model='visits',grid=842,injected=590).alpha_le==0
    rv=meta('rv_check')
    q=table('lick_checks')
    assert len(q)==6 and (rv['original'],rv['n'])==(638,608)
    close(one(q,case='standard').K95,rv['K95'])
    close([rv['K_reference'],rv['K95'],rv['max_i_deg']],[45.22535,2.196,2.06795],1.e-5)
    close([one(q,case='omit_early8').K95,one(q,case='merge_label8').K95],[2.4047,3.5599],1.e-4)
    assert meta('hip_check')['n_used']==71 and meta('hip_check')['omitted_row']==27
    close(meta('long_hip')['preexisting_search_fraction'],2872/10001)
    u=table('long_trial')
    assert ((u.lo<0)&(u.hi>0)).all()
    a=one(table('pic_test'),method='median',model='visits',outer='predicted_b')
    assert a.lo<a.expected<a.hi and a.rms_0>a.rms_fit
    b=table('rv_hosts')
    z=b.query("baseline=='five' and source=='archive' and model=='capped' and method=='median'")
    assert z.label.nunique()==12 and z.hip_id.nunique()==9 and len(z)==12
    assert (b.loc[b.label=='ups And d','gain']>0).all()
    close(one(z,hip_id=56647).asini_uas,7.2216,1.e-4)
    print('Checked target fits, ExoFit cross-checks, 40,000 target simulations, RV limits, Hipparcos, long trial and positive controls.')

def html():
    text=(ROOT/'Explore.html').read_text()
    assert '/*DATA*/null' not in text and TAU in text and BETA in text
    assert '<script src=' not in text and 'fetch(' not in text
    q=np.load(O/'display_spectra.npz',allow_pickle=False)
    assert q['power'].shape==(568,4,842) and np.array_equal(q['days'],GRID)
    assert np.isfinite(q['power']).all() and np.max(q['power'])<=10000
    x=table('comparison_stars')
    assert list(map(tuple,q['indices']))==list(zip(x.source_id,x.method))
    for j,k in enumerate(['raw','old','visits','capped']):
        pos=np.abs(GRID[None,:]-x['peak_'+k].to_numpy()[:,None]).argmin(1)
        scores=q['power'][:,j]
        assert np.array_equal(scores[np.arange(len(scores)),pos],scores.max(1))
    print('All 2,272 displayed spectra agree with the full-precision peak locations.')

def archive():
    sums=ROOT/'SHA256SUMS'
    if not sums.exists():raise FileNotFoundError('No packaged SHA256SUMS manifest')
    records=sums.read_text().splitlines()
    paths=set()
    for line in records:
        h,name=line.split('  ',1)
        p=Path(name)
        assert not p.is_absolute() and '..' not in p.parts and p not in paths
        paths.add(p)
        assert digest(ROOT/p)==h, 'Changed file '+name
    print('Checked',len(records),'packaged file digests.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    if '--archive' in sys.argv:archive()
    inputs()
    validate_visits()
    bright()
    hosts()
    signal()
    html()
    print('All checks passed.')

