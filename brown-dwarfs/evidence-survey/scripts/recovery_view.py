"""Report injection, localisation and false-alarm fractions separately.

Never select on the inserted frequency or use the validation draws to
recalibrate thresholds. A sign randomisation of residuals about a fitted
model can have almost no rank given very few imaging visits. The model
simulations are therefore a separate control throughout.
"""
from summary_views import *
def wilson(k,n,z=1.95996398454):
    p=k/n
    a=p+.5*z*z/n
    d=z*np.sqrt((p*(1-p)+.25*z*z/n)/n)
    return (a-d)/(1+z*z/n),(a+d)/(1+z*z/n)
def report():
    tests=cat(T,'extended_checks_*.csv')
    scores=cat(T,'extended_recovery_*.csv')
    context=cat(T,'extended_context_*.csv').set_index('hd')
    assert len(context)==13 and not context.index.duplicated().any()
    assert set(scores.hd)==set(context.index)==set(tests.hd)
    assert len(tests)==(25*13-3)*4 and len(scores)==len(tests)*4
    assert np.all(scores.n==1024) and np.all(tests.n0==4096)
    assert not scores.duplicated(['hd','schedule','p','m','planet']).any()
    assert not tests.duplicated(['hd','schedule','catalog']).any()
    assert (tests.B_false_count/tests.n0-tests.B_false).abs().max()<1.e-7
    assert (scores.recovered/scores.n-scores.recover).abs().max()<1.e-7
    assert np.all(scores.detected>=scores.recovered)
    checks=[]
    for (k,u),g in tests.groupby(['hd','schedule']):
        assert len(g)==4
        r=g.iloc[0];a=context.loc[k]
        d=dict(hd=k,name=NAMES[k],variant=a.variant,dates=a.dates,nIm=a.n_obs,nB=a.n_obs-(3 if k==206893 else 0),nC=3 if k==206893 else 0,mb=a.mb,ma=a.ma,plx=a.plx,hill=r.hill_au,
               schedule=u,visits=0,seasons=0,precision=0,offsets='existing',new='none')
        if u!='current':
            v,s,h,w,f=u.split('_')
            d.update(visits=int(v[1:]),seasons=int(s),precision=int(h),offsets=w,new=f)
        d.update(grid=r.n_Blines,training=r.n0,validation=r.n0,threshold=r.threshold,nuisance_veto=r.obs_veto,
                 observed_score=r.observed_score,observed_period=r.observed_peak)
        for _,e in g.iterrows():
            d['fp_'+e.catalog]=e.B_false
            d['veto_'+e.catalog]=e.blocked
            d['false_with_gaussian_cut_'+e.catalog]=e.B_false_gaussian_cut
            d['p_'+e.catalog]=e.p_observed
        t=g.loc[g.B_false_count.idxmax()] if g.index.is_unique else g.sort_values('B_false_count').iloc[-1]
        lo,hi=wilson(t.B_false_count,t.n0)
        d.update(fp_max=g.B_false.max(),fp_lo=lo,fp_hi=hi,worst_control=t.catalog,p_max=g.p_observed.max())
        checks.append(d)
    b=save('schedule_check',checks)
    q=b.merge(scores,on=['hd','schedule'],validate='one_to_many')
    assert len(q)==len(scores)
    q['lod'],q['hid']=wilson(q.detected,q.n)
    q['lor'],q['hir']=wilson(q.recovered,q.n)
    q['a_orbit_au']=np.cbrt(q.mb/1047.35*(q.p/365.25)**2)
    q['alpha_uas']=1000*q.a_orbit_au*q.m/q.mb*q.plx
    q['K_edge_circ']=2*np.pi*q.a_orbit_au*q.m/q.mb*149597870700/(q.p*86400)
    q['alias']=q.detect-q.recover
    save('schedule_trials',q)
    sel=q[q.planet==1].copy()
    sel=sel[sel.visits>0]
    base=['hd','p','m','visits','seasons','precision']
    g=sel[(sel.new=='pair')&(sel.offsets=='seasonal')].set_index(base)
    w=g[['name','variant','mb','q','alpha_uas','K_edge_circ','hill_fraction','stable_n','n','detect','recover','lod','hid',
         'lor','hir','stable_detect','stable_recover','alias','fp_max','fp_planet','fp_grouped_planet']].copy()
    for desc,h in [('sky',sel[sel.new=='sky']),('velocity',sel[sel.new=='velocity']),('common',sel[sel.offsets=='common'])]:
        for col in ['detect','recover','fp_max','stable_recover']:w[desc+'_'+col]=h.set_index(base)[col]
    assert len(w)==13*2*3*4*2
    w['delta_recovery']=w.recover-np.maximum(w.sky_recover,w.velocity_recover)
    w['season_penalty']=w.common_recover-w.recover
    w=w.reset_index().sort_values(['m','p','visits','precision','recover'],ascending=[True]*4+[False])
    save('schedule_choices',w)
    q=q[(q.planet==1)&(q.visits>0)&(q.offsets=='seasonal')]
    roi=q.groupby(['visits','seasons','precision','m','hd','name','new']).agg(
      min_recover=('recover','min'),mean_recover=('recover','mean'),mean_detect=('detect','mean'),
      worst_fp=('fp_max','max'),min_hill=('hill_fraction','min'),mean_lost=('alias','mean')).reset_index()
    save('schedule_by_host',roi.sort_values(['m','visits','precision','new','mean_recover'],ascending=[True]*4+[False]))
if __name__=='__main__':report()
