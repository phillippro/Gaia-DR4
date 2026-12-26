"""Read-only integrity and scientific regression tests for the supplement."""
from offset_training import *
from apply_offset import fraction
import argparse

def archive():
    lines=(eg.R/'Orbit.sha256').read_text().splitlines()
    names=set()
    for line in lines:
        h,name=line.split('  ',1)
        f=Path(name)
        assert name not in names and not f.is_absolute() and '..' not in f.parts and eg.R in (eg.R/f).resolve().parents
        assert st.digest(eg.R/f)==h,'Changed file '+name
        names.add(name)
    print('Checked',len(names),'distributed files in orbit_geometry.')

def inputs():
    lock()
    for name in ('Plan','Offset_plan','Mission_plan','Detection_plan','Preservation_plan','Host_check','DR4_check','Band_check'):
        h,f=(eg.R/(name+'.sha256')).read_text().strip().split('  ',1)
        assert f==name+'.md' and st.digest(eg.R/f)==h,name
    for name,h in eg.META['parent'].items():assert st.digest(UP/name)==h,name
    t=st.meta('metadata',UP/'training/inputs')['epoch_sha256']
    for sid in eg.read('stable_stars').source_id.unique():assert st.digest(eg.R/'historical'/(sid+'.csv'))==t[sid]
    obs,c=eg.get()
    assert obs.transit_id.is_unique and list(obs.transit_id)==list(eg.read('tau_visits').transit_id)
    assert eg.read('velocities').n.sum()==638
    assert list(c[c.model.eq('visits')&c.nuisance.eq('base')].tag)==list(eg.TAGS)
    print('Verified eight analysis notes, parent inputs, historical epoch files, Gaia and RV rows.')

def geometry():
    obs,c=eg.get()
    A=eg.wave(obs,eg.DAYS)[0]
    path=590*A@eg.projected(48,60,311)
    X=eg.design(obs)
    h0=st.residual(X[:,:4],path)
    h1=st.residual(X,path)
    eg.check([eg.rms(h0),eg.rms(h1)],[291.61,221.03],.01)
    par=eg.read('parallax_curve').set_index('days')
    eg.check([1-h1@h1/(h0@h0),par.at[385.2,'same_angles'],par.at[385.2,'best_angles'],par.at[365.25,'best_angles']],
             [.42550329,.42550329,.91187233,.99996047],1.e-7)
    for r in c.itertuples():
        t=obs[r.tag+'_held'].values
        L=eg.operator(obs,r.nuisance)
        eg.check([eg.rms(t),eg.rms(t-L@path)],[r.no_orbit,r.reported])
    b=eg.read('bounds')
    assert len(b)==288 and (b.upper>=b.lower).all()
    w=eg.read('witnesses')
    assert len(w)==288 and abs(w.max_difference).max()<1.e-6
    cols=['tag','alpha','K_limit','half_width']
    m=b.merge(w,on=cols,validate='one_to_one')
    eg.check(m.upper,m.rms)
    o=eg.read('optimizer')
    assert len(o)==8 and (o.numeric>=o.lower-1.e-6).all() and (o.numeric<=o.upper+1.e-6).all()
    t=eg.read('random_tests')
    assert t.n.sum()==55296 and (t.random_min>=t.low-1.e-6).all()
    for a,lo in [(590,[11.3983,27.672]),(350,[-6.0004,5.9582])]:
        q=b.query('K_limit==5 and half_width==11.6 and alpha==@a').set_index('tag').loc[list(eg.TAGS)]
        eg.check(q.lower-q.reference,lo,.001)
    ex=eg.read('ccd_examples')
    assert len(ex)==32 and (abs(ex.observed_difference)<=ex.worst_change+1.e-6).all()
    assert eg.read('ccd_bound').query("nuisance=='base'").rms_per_uas.iloc[0]*590<.059
    v=eg.read('rv_band')
    assert len(v)==1398 and v.days.nunique()==233 and v['case'].nunique()==6
    eg.check(v.K95.max(),3.8142,.0001)
    eg.check(v.query("case=='standard' and days==385.2").K95.iloc[0],2.1960,.0001)
    eg.check(590*np.sin(np.deg2rad(48.))/(385.2*eg.KFACTOR),45.23,.01)
    assert eg.read('rv_disks').query("case=='standard'").inradius.min()>=0
    assert list(eg.read('calibration_summary').worse)==[9991,10000]
    print('Reconstructed projection, prediction scores, physical limits and orbit brackets.')

def missions():
    m=eg.read('common_tracks').query("alpha==590 and K_limit==5 and fit=='group'")
    assert set(m.tag)==set(eg.read("calibrations").tag)|{"both_external","both_freeAL","both_raw"}
    assert len(m)==19 and m.low_max_fraction.min()>0 and (m.result=='cannot').all()
    t=eg.read('cell_audit')
    assert t.n.sum()==114688 and t.smallest_margin.min()>=-1.e-8
    h=eg.read('hip_scores').query("time=='EPOCH' and n==71 and alpha==590 and half_width==11.6 and K_limit==5").set_index('fit')
    eg.check(h.loc[['global','group'],'null'],[53.085,59.01],.01)
    eg.check(h.loc[['global','group'],'high_change'],[1.14,-.42],.02)
    r=eg.read('offset_range').query("time=='EPOCH' and K_limit==5").groupby('method').ccd_lower_uas.min()
    eg.check(r.loc[list(eg.TAGS)],[59.624,47.465],.001)
    u=eg.read('influence')
    a=eg.read('influence_refined')
    u=u.set_index(['case','tag'])
    t=a.set_index(['case','tag'])
    assert len(t)==2 and set(t.index).issubset(set(u.index))
    u.loc[t.index,'result']=t.result
    g=u.reset_index()
    g=g[g['case'].str.startswith('drop_')]
    assert len(g)==120 and set(g.result)=={'example','cannot'}
    g=g[g.result=='example']
    assert set(g[g.tag=='median_visits_freeAL']['case'])=={'drop_227','drop_1034'}
    assert 'weighted_visits_freeAL' not in set(g.tag)
    d=eg.read('detection').query("tag=='median_visits' and hip_noise=='block'").set_index(['alpha','injected'])
    assert d.loc[(590,True),'any_both']==9953 and d.loc[(590,True),'gaia_selected_both']==4343
    assert d.loc[(590,False),'any_both']==100 and d.loc[(350,False),'any_both']==2537
    t=eg.read('detection_observed')
    assert list(t.common)==[0,0,12,0] and not t.selected_improves_both.any()
    print('Checked common-track inequalities, Hipparcos sensitivity and simulation counts.')

def offsets():
    for name,mode,expect in [('offset','partial',[0.,.41192733]),('preserve','preserve',[.037671545,.086908684])]:
        x=eg.read(name+'_draws')
        assert len(x)==20002 and x.fraction.between(0,1).all()
        assert (x.loss_mixed<=np.minimum(x.loss_fixed,x.loss_free)+1.e-10).all()
        b=eg.read(name+'_rules');p=eg.read(name+'_point')
        eg.check(b.fraction,p.fraction,1.e-7)
        eg.check(x[x.draw==0].fraction,expect,1.e-7)
        eg.check([fraction(mode,k) for k in st.METHODS],expect,1.e-7)
        r=eg.read(name+'_training')
        stars=eg.read(name+'_controls')
        assert len(r)==116 and len(stars)==248 and set(r.source_id).isdisjoint(stars.source_id)
        assert st.TAU not in (set(r.source_id)|set(stars.source_id))
        for k,df in r.groupby('method'):
            assert df.source_id.nunique()==58
            den=2*df.M00+2*df.M01+df.M11
            z=np.clip(-(df.M01/den).sum()/(df.M11/den).sum(),0.,1.)
            eg.check(z,fraction(mode,k))
        a=eg.read(name+'_tests').query("sample=='new' and group=='all' and reference=='fixed'").set_index('method')
        for key,d in stars.query("batch!='original'").groupby('method'):
            gain=d.cv_fixed-d.cv_partial
            assert len(gain)==99 and (gain>0).sum()==a.loc[key,'improved']
            eg.check(np.median(gain),a.loc[key,'median'])
        assert list(a.improved)==([0,62] if name=='offset' else [39,56])
    a=eg.read('offset_audit')
    assert len(a)==66 and abs(a.fraction_difference).max()<1.e-6 and abs(a.loss_difference).max()<1.e-9
    d=eg.read('preserve_identity')
    assert d.source_id.nunique()==183 and d.training.sum()==58 and d.tau.sum()==1
    assert abs(d.injected_change).max()<1.e-7
    v=eg.read('preserve_curve').query("rule=='preserve' and period==385.2")
    assert len(v)==2 and v.max_relative_response_change.max()<1.e-8
    x=eg.read('application_checks')
    assert len(x)==8 and abs(x[x['mode']=='preserve'].injection_effect).max()<1.e-7
    z=eg.read('preserve_target')
    eg.check(z.no_orbit,[334.61318,382.09956],.0001)
    eg.check(z.free_orbit,[341.34086,451.02561],.0001)
    assert len(eg.read('preserve_injections'))==4
    eg.check(eg.read('preserve_injections').query("method=='weighted' and alpha==350").positive_share.iloc[0],688/2048)
    print('Checked both nested training rules, identity, 99 held stars and CLI predictions.')

def controls():
    t=eg.read('stable_stars')
    assert len(t)==16 and set(t[t.fixed_gain>0].hip_id)==set(t[t.preserve_gain>0].hip_id)=={112724}
    a=eg.read('stable_deletions')
    assert len(a)==2384 and a[a.hip_id==112724].gain.min()>4.8
    k=eg.read('known_hosts')
    assert k.label.nunique()==13 and len(k)==26
    assert k[k.label.isin(['beta Pic c','ups And d'])].preserve_gain.min()>120.
    d=eg.read('nss_orbits')
    assert len(d)==12 and set(d.hip_id)=={112724,68895,83000}
    assert d[d.model=='raw'].fixed_gain.min()>150. and d[d.model=='visits'].fixed_gain.max()<-60.
    assert d.sky_difference_uas.max()<.001 and (d.rv_used==0).all()
    sens=eg.read('nss_sensitivity')
    assert len(sens)==24 and (sens.ntrain_draws==10000).all() and (sens.gain<0).all()
    y=sens[sens.rule=='reference']
    assert len(y)==8 and set(y[y.joint_hi>0].hip_id)=={83000} and (y.joint_hi>0).sum()==1
    eg.check(y[y.hip_id==8102].scale,[.2220815,-.0193231],1.e-6)
    a=eg.read('nss_training')
    assert len(a)==58 and list(a[['near_year','DR4','DR4_or_prior']].sum())==[2,9,15]
    u=eg.read('nss_tau')
    assert len(u)==6 and (u.gain<0).all()
    r=eg.read('nss_stars')
    assert len(r)==594 and set(r.source_id).isdisjoint(a.source_id)
    for x in eg.read('nss_tests').itertuples():
        v=r[(r.rule==x.rule)&(r.method==x.method)]
        diff=v.gain_full if x.reference=='visits' else v.gain_old
        eg.check(diff.median(),x.median)
        assert len(diff)==99 and (diff>0).sum()==x.improved
    print('Checked RV controls, every deletion, same-release orbits and refitted calibrations.')

def band():
    b=eg.read('band_gaia')
    assert len(b)==8 and (b.low<=b.high).all()
    a=b.query("alpha==590").set_index('tag').loc[list(eg.TAGS)]
    eg.check(a.low_change,[9.64909,-2.15894],.0001)
    eg.check(a.days,[370.7,362.])
    d=eg.read('band_disks')
    assert len(d)==d.days.nunique()==1001 and eg.read('band_curves').shape[0]==8008
    assert len(eg.read('band_rv'))==6006 and d.K95_max.max()<7.
    eg.check(d.K95_max.max(),6.89747,.0001)
    eg.check(np.hypot(d.cosine,d.sine),d.K)
    c=eg.read('band_common')
    u=eg.read('band_common_7')
    for v in [c,u]:
        z=v.query("alpha==590")
        assert set(z[z.result=='example'].tag)=={'weighted_visits_freeAL'}
        assert (z[z.tag.isin(eg.TAGS)].low_max_fraction>0.).all()
    # The 7 m/s three-score numerical example supersedes a coarse unresolved case.
    w=eg.read('band_joint_example').iloc[0]
    assert w.upper<0. and w.K<=7.
    j=eg.read('band_disk_cells')
    assert len(j)==102 and min(j.low.min(),j.elsewhere.min())>0.
    assert eg.read('band_refined').query("alpha==590").low.min()>.00078
    ex=eg.read('band_examples')
    f=ex.query("case=='rv_centre' and tag=='weighted_visits' and alpha==590").iloc[0]
    eg.check([f.days,f.K,f.weighted_visits,f.median_visits,f.hip_change],[362.,3.27181,-2.02708,28.62708,42.39267],.0001)
    assert f.inside and f.distance<1.e-6
    f=ex.query("case=='common' and days==365.85").iloc[0]
    assert f.inside and f.weighted_visits_freeAL<0 and f.weighted_visits>0 and f.hip_change<0
    q=eg.read('band_velocities')
    assert len(q)==6*len(ex) and q[q['case']=='joint7'].K95.max()<7.
    for tag in list(eg.TAGS)+[s+'_freeAL' for s in eg.TAGS]:
        assert (ex[tag]-ex[tag+'_ccd']).abs().max()<.01
    print('Verified the 310 to 410 day search, RV phase, catalogue conventions and CCD examples.')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--archive',action='store_true',help='also check each file in Orbit.sha256')
    args=ap.parse_args()
    if args.archive:archive()
    inputs();geometry();missions();offsets();controls();band()
    print('All supplement checks passed.')
