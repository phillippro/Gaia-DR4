#!/usr/bin/env python3
"""Numerical checks against reduced files. Never reads raw downloads or changes results."""
from pathlib import Path
import argparse, csv, hashlib, re
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from orbit_check import measure, rowargs
HERE=Path(__file__).resolve().parent
OUT=HERE/'out'
def t(key):
    return pd.read_csv(OUT/(key+'.tsv'),sep='\t',dtype={'source_id':str,'transit_id':str,'id':str},low_memory=False)
def close(x,y,tol=1.e-7):
    np.testing.assert_allclose(x,y,atol=tol,rtol=1.e-10)
def one(z):
    assert len(z)==1
    return z.iloc[0]
def plans():
    for k in sorted(HERE.glob('*lan.sha256')):
        h,f=k.read_text().split()
        assert hashlib.sha256((HERE/f).read_bytes()).hexdigest()==h,f
    print('Local design records passed.')
def census():
    a=t('window_census')
    q=one(a[(a.G=='all')&a.family.isna()&a.solution_type.isna()])
    assert list(q[['nperiod','nsrc','ncentral','nsrc_central']])==[563689,529726,140130,132013]
    n=t('bright_nss')
    assert n.source_id.nunique()==224 and len(n)==371 and n.loc[n.middle,'source_id'].nunique()==96
    c=t('candidate_window').query('middle and candidate_type')
    assert c.source_id.nunique()==5
    assert set(c.gaia_candidate_id)==set(t('orbits').query('310<=P<410').candidate_id.dropna())
    d=t('orientation')
    assert len(d)==d.source_id.nunique()==147
    supp=d[d.run=='supp']
    b=supp[supp.G<4];f=supp[supp.G>=4]
    assert (len(b),b.middle.sum(),len(f),f.middle.sum())==(39,31,86,32)
    odds,p=fisher_exact([[31,8],[32,54]])
    close([odds,p],[6.5390625,1.49e-5],6e-8)
    z=supp[(supp.G<3.81)&supp.middle]
    assert len(z)==28 and z.external.sum()==14 and z.strict_sample.sum()==9
    assert (z.cos_minus>0).all() and (z.early_comparison|z.candidate|z.pilot).equals(~z.external)
    close([z.cos_minus.median(),z[z.external].cos_minus.median()],[.905,.912],.0005)
    q=z.merge(t('oa_covariance'),on='source_id')
    assert q.used_y.sum()==24 and (q.cos_q05>0).sum()==13
    assert [b.loc[b.middle,'sat'].sum(),b.loc[b.middle,'used'].sum(),b.loc[~b.middle,'sat'].sum(),b.loc[~b.middle,'used'].sum()]==[21234,21235,3957,3958]
    a=t('epoch_statistics')
    assert len(a)==a.source_id.nunique()==226 and a.n_visit.sum()==17916
    assert a.used.sum()==157730
    q=t('source_audit')
    assert (q.agis==q.astrometric_n_good_obs_al).all() and q.agis.sum()==157803
    assert q.small_visits.sum()==73 and (~q.main_matches).sum()==38
    assert (q.agis-q.small_visits==q.used).all()
    z=z[z.eligible]
    assert len(z)==17 and z.external.sum()==6
    scores=t('orientation_scores')
    for key,raw,corr,free in [('median',123,-98,9),('weighted',113.5,-93,7)]:
        s=scores[(scores.method==key)&scores.source_id.isin(z.source_id)]
        p=s.pivot(index='source_id',columns='model',values='gain_fixed')
        assert p.shape==(17,3) and (p.raw>0).all() and (p.visits<0).all()
        close(p[['raw','visits']].median(),[raw,corr],.51)
        assert (s.loc[s.model=='visits','gain_free']>0).sum()==free
        close(s.gain_fixed,s.base-s.fixed)
    print('Counts, overlaps, gate flags, uncertainties and held-out gains passed.')
def geometry():
    scans=t('scans')
    assert not scans.duplicated(['source_id','transit_id']).any()
    assert scans.ccd.sum()==157730 and len(scans)==17916
    group={k:a for k,a in scans.groupby('source_id')}
    annual=[];rot=[]
    cols=['east','north','mu_e','mu_n','pf']
    for a in group.values():
        X=a[cols].values
        t0=a.year_offset.values*2*np.pi
        B=np.column_stack([X[:,:2]*z[:,None] for z in [np.cos(t0),np.sin(t0)]])
        y=np.ones(len(a))
        def off(x,v):return v-x@np.linalg.lstsq(x,v,rcond=None)[0]
        e=off(np.c_[X,B],y)
        d=off(X,y)
        annual.append(1.-(e@e)/(d@d))
        f=off(X,a.fz.values)
        rot.append((d@f)/(np.linalg.norm(d)*np.linalg.norm(f)))
    close(np.sort(annual),np.sort(t('constant_response').R_year),2.e-10)
    close(np.median(annual),.99982,.000005)
    close(np.median(rot),.99997,.000005)
    G=t('projection_checks').set_index(['sample','label'])
    assert len(G)==165 and G.index.is_unique
    diffs=[]
    for sample,key in [('family','oa_elements'),('case','orbits')]:
        for r in t(key).to_dict('records'):
            a=group[r['source_id']]
            test=measure(a.year_offset.values,a[cols].values,*rowargs(r))
            v=G.loc[(sample,r['label'])]
            for k,val in test.items():close(v[k],val,2.e-8)
            diffs.append(abs(v.C-test['C']))
    z=G.loc['case','Tau Ceti']
    close([z.C,z.parallax_loss,z.circular_offset_power_at_period],[.784090062,.425503287,.93322407])
    g=t('target_loss')
    assert len(g)==165 and g.abs_difference.max()<1.e-11
    close(1-g.C**2,g.remains)
    close(one(g[g.label=='Tau Ceti']).rms6,137.181398,.000001)
    print('Recomputed the annual response in 226 scan patterns and 165 projected tracks. Maximum difference in C',max(diffs))
def velocity():
    # Independent velocity evaluation by true anomaly, followed by full least squares.
    V=t('velocities');q=t('velocity_test').query("series=='primary' and not slope").set_index('label')
    E=t('orbits')
    for r in E.itertuples():
        a=2*np.pi*149597870700*r.alpha*np.sin(np.deg2rad(r.inc))/(r.plx*86400*r.P*np.sqrt(1-r.e*r.e))
        close(a,r.K)
        if r.label not in q.index:continue
        v=V[(V.HD==r.HD)&(V.series!='DACE_tell')]
        if r.HD==30652:v=v[v.series!='Fischer']
        dt=v.t.values-2457936.875
        M=(2*np.pi*(dt-r.t0)/r.P)%(2*np.pi)
        lo,hi=M-r.e,M+r.e
        for _ in range(58):
            x=(lo+hi)/2.
            m=x-r.e*np.sin(x)<M
            lo=np.where(m,x,lo);hi=np.where(m,hi,x)
        nu=np.arctan2(np.sqrt(1-r.e**2)*np.sin(x),np.cos(x)-r.e)
        w=np.deg2rad(r.omega)
        X=pd.get_dummies(v.era,dtype=float).values
        if r.HD==128898:
            ph=2*np.pi*dt/4.479
            X=np.c_[X,np.cos(ph),np.sin(ph),np.cos(2*ph),np.sin(2*ph)]
        D=np.c_[X,np.cos(nu+w)+r.e*np.cos(w)]
        b,ss,rank,_=np.linalg.lstsq(D,v.rv.to_numpy(),rcond=None)
        err=np.sqrt(ss[0]/(len(v)-rank)*np.linalg.inv(D.T@D)[-1,-1])
        assert len(v)==q.loc[r.label,'N']
        close([b[-1],err],q.loc[r.label,['b','se']].astype(float).values,2.e-6)
    close([q.loc['Tau Ceti','b'],q.loc['Tau Ceti','se']],[-.543214556,.281038408])
    assert len(q)==16 and q.loc['Tau Ceti','N']==1091
    f=t('figure_audit')
    f=f[f.HIP.isin([112724,68895,83000])]
    assert f.n.sum()==f.n_error.sum()==53 and f.max_dJD.max()<.315 and f.max_dv.max()<.024
    a=t('rvs_available')
    assert (len(a),a.n.sum(),(a.n>0).sum(),(a.status=='empty').sum())==(224,5738,137,5)
    r=t('rvs_checks')
    assert len(r)==81
    q=r[(r.G<4)&r.middle]
    assert len(q)==8 and set(q.loc[q.cos_minus<0,'HIP'])=={61199,113638}
    h=t('hip_audit')
    assert len(h)==13 and list(h.loc[~h.accepted,'HIP'])==[17378]
    v=t('joint_fixed')
    p=t('joint_points')
    assert len(E)==18 and E.source_id.nunique()==13
    for r in E.itertuples():
        z=v[(v.label==r.label)&(v.method=='median')&(v.variant=='base')]
        model='visits' if (z.model=='visits').any() else 'raw'
        j=one(z[z.model==model]);d=p[(p.label==r.label)&(p.method=='median')&(p.variant=='base')&(p.model==model)]
        assert set(d.block)==set(j.blocks)
        for k in j.blocks:assert (d.block==k).sum()==j[k+'_n']
        for k in ['fixed','common']:close(j[k+'_gain'],sum(j[z+'_'+k] for z in j.blocks),1.e-5)
        A=np.array([[j.q0,j.q2],[j.q1,j.q3],[j.q5,j.q4]])
        close(A.T@A,np.eye(2)*(j.alpha_mas*1000)**2,1.e-5)
        if r.label=='Tau Ceti':
            close(j.K,.132371136)
            assert (j.G_n,j.H_n,j.V_n)==(59,71,1091)
    print('Ground velocities, Hekker extraction, RVS selections, Hipparcos and all atlas fits passed.')
def temporal():
    q=one(t('tau_peaks').query("method=='median' and model=='visits' and variant=='base' and window=='year'"))
    close([q.P,q.K,q.gain,q.V_part],[363.5773,.85,21.31,20.61],.005)
    d=t('tau_crosscheck')
    assert len(d)==14 and (d.n_grid==149400).all() and abs(d.difference).max()<1.e-9
    v=one(t('rv_season').query("series=='joint_RV' and model=='offset' and peak"))
    assert v.iters==9999 and v.seasons==31 and v.exceed==1403
    close((v.exceed+1)/(v.iters+1),.1404)
    e=t('espresso_nights').query("sample=='guard' and product=='standard' and era=='ESPRESSO19'")
    assert e.n.sum()==2077 and len(e)==113 and e.t.min()>t('velocities').query('HD==10700').t.max()
    r=one(t('orbits').query("label=='Tau Ceti'"))
    u=np.cos(2*np.pi*(e.t.values-2457936.875)/r.P+np.deg2rad(r.omega))
    w=u-u.mean()
    y=e.rv.values-e.rv.mean()
    B=w@y/(w@w)
    se=np.linalg.norm(y-w*B)/np.sqrt((len(e)-2)*(w@w))
    rms=lambda a:np.sqrt(np.mean(a*a))
    close([B,se,rms(y),rms(y-r.K*w)],[.20125615,.18492764,.89964764,20.6936777],5.e-7)
    z=np.cos(2*np.pi*(e.t.values-2457936.875)/q.P+np.deg2rad(q.omega))
    close(rms(y-q.K*(z-z.mean())),.90094,1.e-5)
    print('Near-year joint peak, season trials and independently evaluated later ESPRESSO predictions passed.')
def simulations():
    q=t('simulation_inputs').drop_duplicates('source_id')
    assert q.batch.value_counts().to_dict()==dict(train=58,original=25,adjacent=33,outer=66)
    a=t('matched_stars').query("method=='median' and background=='constant'")
    s=a[(a.period==385.2)&(a.alpha==600)].pivot(index='source_id',columns='model',values='recovered')
    z=a[a.period==0].groupby('model').detected.mean()
    keys=['raw','old','visits']
    assert s.shape==(99,3) and (a.tests==256).all()
    close(s[keys].mean(),[.6607481,.7560764,.7427794],1.e-6)
    close(z[keys],[.047901,.049519,.049676],1.e-6)
    b=t('alignment_stars')
    assert len(b)==99*2*4*2*2*3 and (b.nearer<=b.recovered).all()
    d=b.query("method=='median' and shape=='random' and period==385.2 and alpha==600")
    x=d.pivot(index='source_id',columns='model',values='recovered')
    close(x.loc[s.index,keys],s[keys])
    close(d.groupby('model').nearer.mean()[keys+['target']],[.5616714,.671875,.655303,.4910432],1.e-6)
    close(x.target.mean(),.572443,.000001)
    print('Independent, paired and direction-specific recovery counts passed.')

def harmonic():
    data=t('annual_harmonics')
    assert data.groupby('field').size().to_dict()=={0:226,1:225,2:225}
    assert data.success.all() and data.max_component.max()<.0699
    assert (data.twice<data.circular).all() and (data.twice_fixed<data.circular_fixed).all()
    assert (data.free<=data.twice+1.e-12).all()
    q=data.query('field==0').set_index('source_id')
    assert q.index.is_unique
    close(q.e.median(),.0332266,1.e-6)
    close(q.twice.median(),6.7922e-6,2.e-10)
    close(q.twice_fixed.median(),7.60796e-6,2.e-10)
    close(q.circular,1.-t('constant_response').set_index('source_id').loc[q.index].R_year,2.e-12)
    plane=t('plane_harmonics')
    close(np.diff(np.log2(plane.twice.values)),-2.,.001)
    # Independently form the nine-column design by direct iteration.
    for sid,g in t('scans').groupby('source_id'):
        row=q.loc[sid]
        X=g[['east','north','mu_e','mu_n','pf']].values
        u=-np.ones(len(g))
        def rss(A):
            beta=np.linalg.lstsq(A,u,rcond=None)[0]
            err=u-A@beta
            return err@err
        base=rss(X)
        m=2*np.pi*(g.year_offset.values-(row.peri_jd-2457936.875)/365.25)
        for k,e,shift in [('earth',.0167,0.),('twice',.0334,0.),('opposite',.0334,.5),
                          ('free',row.e,row.phase_days/365.25)]:
            M=m-2*np.pi*shift;E=M
            for _ in range(14):E=M+e*np.sin(E)
            a=X[:,:2]*(np.cos(E)-e)[:,None]
            b=X[:,:2]*(np.sqrt(1.-e*e)*np.sin(E))[:,None]
            check=rss(np.c_[X,a,b])/base
            assert abs(row[k]-check)<5.e-12,(sid,k,row[k],check)
    print('Direct nine-column fits verified the eccentricity comparison across 226 scan patterns.')
def field():
    sample=t('field_frame').query('selected')
    assert len(sample)==535 and (sample.phot_g_mean_mag<4).sum()==375
    assert not (sample.previous|sample.census).any()
    assert set(sample.source_id).isdisjoint(t('epoch_statistics').source_id)
    a=t('field_coverage')
    assert set(a.source_id)==set(sample.source_id) and len(a)==535
    z=a.query("status=='ok'").set_index('source_id')
    estimates=t('field_measurements').set_index(['source_id','method'])
    assert len(estimates)==2*len(z)
    by=t('field_summary').set_index(['band','method'])
    scans=t('field_visits')
    assert len(scans)==z.visits.sum() and set(scans.source_id)==set(z.index)
    for sid,d in scans.groupby('source_id'):
        assert len(d)>=20 and d.group.nunique()>=10
        X=np.c_[d[['east','north','mu_e','mu_n','pf']].values,np.ones(len(d))]
        v,_,rank,_=np.linalg.lstsq(X,d[['median','weighted']].values,rcond=None)
        assert rank==6
        for i,method in enumerate(['median','weighted']):close(v[-1,i],estimates.loc[(sid,method),'offset'],1.e-6)
    combined=estimates.reset_index().merge(z[['band']],left_on='source_id',right_index=True)
    for key,d in combined.groupby(['band','method']):
        r=by.loc[key]
        close([len(d),(d.offset<0).sum(),d.offset.median(),d.peak.between(310,410,inclusive='left').sum()],
              [r.n,r.negative,r['median'],r.annual])
    o=t('field_holdout')
    close(o.gain_old,o.raw-o.old)
    close(o.gain_visits,o.raw-o.visits)
    close(o.increment,o.old-o.visits)
    print('Independent field roster, offsets and paired corrections passed for',len(z),'usable stars.')
def exofit():
    z=t('exofit_fits')
    assert len(z)==30 and z.source_id.nunique()==5 and z.max_diff_uas.max()<3.e-6
    assert len(z.archive_sha256.unique())==1 and z.archive_sha256.iloc[0]=='854e662db9980a24866b088b4d46e1d8f49315ea444a0591ee418af5cba57fc7'
    j=z.merge(t('named_astrometry').query("mode=='frozen' and nuisance=='five'"),
            on=['label','source_id','method','model'],validate='one_to_one',suffixes=('','_project'))
    assert len(j)==30
    close(j.cv5,j.base,.0001);close(j.cv9,j.free,.0001)
    close(j.alpha*1000,j.axis_free_uas,.0001)
    a=t('exofit_points')
    assert len(a)==z.n.sum()
    close(a.five-a.orbit,a.residual)
    print('ExoFit tracks agree with five- and nine-parameter project fits in all 30 cases.')
def joint_trials():
    ref=t('tau_profile').query("method=='median' and model=='visits' and variant=='base'").sort_values('P')
    p=t('joint_null_profile')
    assert len(ref)==len(p)==205
    close(ref.P,p.P);close(ref.gain,p.physical);close(p.direct,p.feasible)
    assert np.all((p.physical>=p.feasible-2.e-8)&(p.physical<=p.unrestricted+2.e-8))
    assert (p.physical-p.feasible).max()<.00015
    checks=t('joint_null_checks')
    assert len(checks)==18 and (checks.n_grid==149400).all()
    assert ((checks.feasible>checks.threshold)==(checks.best>checks.threshold)).all()
    assert abs(checks.difference).max()<.0000005
    close(checks.best-checks.feasible,checks.difference)
    all_trials=t('joint_null_trials')
    tab=t('joint_null')
    assert len(all_trials)==3*9999 and len(tab)==9
    assert not all_trials.duplicated(['mode','draw']).any() and all_trials.P.isin(p.P).all()
    observed=one(t('tau_peaks').query("method=='median' and model=='visits' and variant=='base' and window=='year'"))
    targets={'refined':observed.gain,'K26':one(p[p.P==385.2]).physical,'grid':p.physical.max()}
    for row in tab.itertuples():
        v=all_trials[all_trials['mode']==row.mode]
        assert len(v)==row.draws==9999 and set(v.draw)==set(range(1,10000))
        close(targets[row.test],row.threshold)
        hit=(v.fixed_feasible if row.test=='K26' else v.best_feasible)>row.threshold+2.e-8
        poss=v['possible_'+row.test]
        assert not (hit&~poss).any() and (hit.sum(),poss.sum())==(row.lower,row.upper)
        assert row.unresolved==row.upper-row.lower
        close([row.frac_lo,row.frac_hi],[hit.mean(),poss.mean()])
    assert tab.unresolved.sum()==1
    assert list(tab[tab.test=='refined'].lower)==[1740,1741,1834]
    assert list(tab[tab.test=='K26'].lower)==[7283,7797,7410]
    print('Joint sign tests, trial counts and threshold checks passed.')

def exports():
    a=t('annual_orbits').set_index('source_id')
    assert a.shape==(147,57) and a.index.is_unique
    assert set(a.index)==set(t('oa_elements').source_id)
    assert ((a.run=='supp')&a.P_d.between(310.,410.,inclusive='left')&(a.G<3.81)).equals(a.primary)
    assert a.primary.sum()==28 and a.external[a.primary].sum()==14
    assert a.eligible.sum()==23 and a.color_inside[a.eligible&a.primary].sum()==10
    assert a.rvs_n.notna().sum()==81 and a.C_cov_usable.sum()==140
    close(a.lost_to_target_offset,a.C**2)
    assert (a.C*a.orbit_as_offset_uas<=0.).all()
    b=t('orientation').set_index('source_id').loc[a.index]
    close(a.C,b.cos_minus);close(a.gate4_fraction,b.f_gate);close(a.saturation_fraction,b.f_sat)
    scores=t('orientation_scores').query("mode=='frozen' and nuisance=='five'")
    for (method,model),z in scores.groupby(['method','model']):
        prefix=method+'_'+{'raw':'raw','old':'affine','visits':'visit'}[model]
        for suffix,ref in [('rms_uas','base'),('gain_uas','gain_fixed')]:
            col=prefix+'_'+suffix
            assert set(a.index[a[col].notna()])==set(z.source_id)
            close(a.loc[z.source_id,col],z[ref])
    v=t('transfer_checks')
    assert len(v)==330 and v.source_id.nunique()==165 and set(v['sample'])=={'field','census'}
    assert v.visit_error_uas.max()<1e-7 and v.projected_error_uas.max()<1e-7
    assert v.groupby('method').n.sum().eq(10653).all()
    visits=t('tau_visits')
    ccd=t('tau_ccd')
    assert len(visits)==59 and len(ccd)==522 and visits.group.nunique()==30
    assert set(visits.transit_id)==set(ccd.transit_id) and not ccd.duplicated(['transit_id','af_index']).any()
    assert set(visits.source_id)==set(ccd.source_id)=={'2452378776434477184'}
    X=ccd['east north mu_e mu_n pf'.split()].values
    ccd['res']=1000.*(ccd.al_mas-X@np.linalg.lstsq(X,ccd.al_mas,rcond=None)[0])
    orders=ccd.groupby('transit_id')
    close(orders.res.median().loc[visits.transit_id],visits['median'],1.e-4)
    close([np.average(z.res,weights=z.sigma_mas**-2) for _,z in orders],
          visits.set_index('transit_id').sort_index().weighted,1.e-4)
    print('Public orbital table, calibration transfer, and 522-CCD example passed.')


def amplitude():
    from orbit_check import prediction,residual
    field=t('field_coverage').query("status=='ok'").set_index('source_id')
    field=field.join(t('field_measurements').pivot(index='source_id',columns='method',values='offset')).sort_index()
    z=t('magnitude_orbits');q=t('magnitude_field')
    assert len(z)==165*6 and len(q)==471*6 and z.source_id.nunique()==150
    assert not z.duplicated(['sample','label','method','k']).any()
    assert set(z.source_id).isdisjoint(field.index) and set(q.source_id)==set(field.index)
    # Recompute every local median and exclude the field target under test.
    a=field[['median','weighted']].to_numpy()
    for target,g in pd.concat([q,z],ignore_index=True).groupby('source_id'):
        assert g.G.max()-g.G.min()<1e-8
        delta=np.where(field.index==target,np.inf,abs(field.G-g.G.iloc[0]))
        order=np.argsort(delta,kind='stable')
        for k in (11,21,41):
            p=np.median(a[order[:k]],axis=0)
            for j,method in enumerate(['median','weighted']):
                v=g.prediction[(g.k==k)&(g.method==method)]
                assert len(v) in [1,2,3] and 6*len(v)==len(g)
                close(v,p[j])
    b=z[z.primary&(z.method=='median')&(z.k==21)]
    assert len(b)==28 and (b.raw_gain>0).all() and (b.base_gain>0).all()
    assert set(b.loc[b.corrected_gain>0,'label'])=={'HIP 80816','HIP 2920','HIP 35350'}
    close(abs(b.prediction-b.catalog).median(),89.2,.055)
    s=z[(z.run=='supp')&~z.central&(z.G<3.81)&(z.k==21)&(z.method=='median')]
    assert len(s)==8 and (s.corrected_gain>0).all()
    u=q[(q.k==21)&(q.method=='median')&(q.G<3.81)]
    assert len(u)==204
    close([abs(u.error).median(),abs(u.flat-u.measured).median()],[141.2,271.5],.06)
    m=t('magnitude_summary').query("sample=='primary'").sort_values(['method','k'])
    assert list(m.positive_after)==[6,3,4,4,5,5]
    beta=t('beta_her_fits')
    obs=t('beta_her_points')
    assert len(beta)==18 and len(obs)==300
    scans=t('scans').set_index('source_id').loc['1297565458994346240'].set_index('transit_id')
    rms=lambda v:np.sqrt(np.mean(v*v))
    for r in beta[beta.P==411.04].itertuples():
        assert r.e==.5613 and r.periastron==2453315.12 and r.reference_K_kms==13.05
        x=obs[(obs.method==r.method)&(obs.model==r.model)]
        d=scans.loc[x.transit_id]
        X=d['east north mu_e mu_n pf'.split()].values
        v=prediction(d.year_offset.values,X,r.P,r.e,r.periastron-2457936.875,
                     r.inc_deg,r.node_deg,r.omega_deg,r.axis_mas*1000.)
        Y=d[r.method].values
        if r.model=='free':X=np.c_[X,np.ones(len(X))]
        else:Y=Y-r.offset_uas
        close(residual(X,v),x.orbit_uas,2.e-5)
        close(residual(X,Y),x.al_uas,2.e-5)
        close(x.al_uas-x.orbit_uas,x.res_uas)
        close([rms(x.cv0_uas),rms(x.cv_orbit_uas)],[r.cv0_uas,r.cv_orbit_uas])
        K=2*np.pi*149597870.7*r.axis_mas*np.sin(np.deg2rad(r.inc_deg))/(r.plx_mas*r.P*86400*np.sqrt(1.-r.e**2))
        close(K,r.K_kms)
    b=beta[beta.P==411.04].set_index(['method','model'])
    close(b.loc[('median','raw'),'K_kms'],13.2962,.0001)
    close(b.loc[('median','field'),'K_kms'],11.0677,.0001)
    assert abs(beta.K_shifted_kms-beta.K_kms).max()<.04
    for _,g in beta.groupby(['method','model']):
        assert abs(g.K_kms-g.loc[g.P==411.04,'K_kms'].item()).max()<.06
    print('Magnitude-only predictions, external groups, and spectroscopic control passed.')


def documents():
    import fitz
    for key in ['Letter','Evidence']:
        f=fitz.open(HERE/(key+'.pdf'))
        body='\n'.join(p.get_text() for p in f)
        assert '??' not in body and '\ufffd' not in body
        assert '385.2' in body and '1,740' in body and len(f)>=6
        links=[x for p in f for x in p.get_links()]
        assert all(0<=x['page']<len(f) for x in links if x['kind'] in (fitz.LINK_GOTO,fitz.LINK_NAMED))
        # pdfLaTeX normally uses named destinations for references and contents.
        names=f.resolve_names()
        assert all(names[x['nameddest']]['page']==x['page'] for x in links if x['kind']==fitz.LINK_NAMED)
        assert all(x['uri'].startswith('https://') for x in links if x['kind']==fitz.LINK_URI)
        assert all(0<=p[2]-1<len(f) for p in f.get_toc())
        if key=='Evidence':
            toc=f.get_toc()
            assert len(f)==49 and len(toc)==49
            for p,term in [(40,'13,343'),(41,'correction'),(42,'Repeatability'),
                           (43,'167,690'),(44,'19,569'),(45,'576'),(46,'parallax'),(47,'field'),(48,'18.858')]:
                assert term.lower() in f[p].get_text().lower(),(p+1,term)
            assert 'calibration' in f[0].get_text().lower() and '385.2' in f[19].get_text()
            assert '21' in f[37].get_text() and '80816' in f[38].get_text()
            assert [x[2] for x in toc]==list(range(1,len(f)+1))
            assert sum(x[1].startswith('FIT ') for x in toc)==18
            assert all(('FIT %02d'%i) in f[i+18].get_text() for i in range(1,19))
        print(key,len(f),'pages,',len(links),'links.')
    tex=(HERE/'Letter.tex').read_text().replace(r'\input{field_section.tex}',(HERE/'field_section.tex').read_text())
    assert tex.count(r'\begin{figure*}')==4 and tex.count(r'\begin{table*}')==1
    assert len(tex.split(r'\begin{abstract}')[1].split(r'\end{abstract}')[0].split())<250
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf',action='store_true',help='Also check the two typeset documents using PyMuPDF')
    args=parser.parse_args()
    if not __debug__:raise SystemExit('Use Python without -O')
    plans();census();geometry();velocity();temporal();simulations();exofit();field();harmonic();joint_trials();exports();amplitude()
    import subprocess,sys
    subprocess.run([sys.executable,'-B',str(HERE/'magnitude_extension/verify_extension.py')],check=True)
    if args.pdf:documents()
    print('All requested checks passed.')
if __name__=='__main__':main()
