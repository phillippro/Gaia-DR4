"""Descriptive fate and tidal-scale checks. None change the primary outcomes."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

from analyse import HERE, RESULTS, read_table, save, paired
from mechanism import orbital_inputs, OBSERVED_DAYS, DAY_PER_YEAR

KEY=['group','age','j']


def inclination_events(outcomes,events):
    """Describe the first crossing of 90 degrees, including losses and wide, cold orbits."""
    cols=['group','j','yr','a','e','psi','mutual','qc']
    markers=events[(events['mask'].astype(int)&(1<<8))!=0][cols]
    markers=markers.rename(columns={k:k+'_flip' for k in cols[2:]})
    assert not markers.duplicated(['group','j']).any()
    x=outcomes[outcomes.flip==1].merge(markers,on=['group','j'],how='left',validate='many_to_one')
    assert np.allclose(x.t_flip,x.yr_flip,rtol=0,atol=1.e-6)
    assert x.a_flip.gt(0).all() and (x.e_flip<=1).all() and (x.psi_flip>=90.-1.e-7).all()
    assert (x.t_flip<=x.observed_yr+1.e-6).all()
    x['dt_to_loss']=np.where(x.loss==1,x.observed_yr-x.t_flip,np.nan)
    x['retrograde_at_age']=np.where(x.status=='active',
                               ((x.a_at>0)&(x.e_at<1)&(x.psi_at>90)).astype(int),np.nan)
    columns=KEY+['id','phase','B','qc0','t_c10','t_e40','t_e90','t_flip','a_flip','e_flip',
                 'psi_flip','mutual_flip','qc_flip','t_HJ','retro_first','observed_yr','status',
                 'dt_to_loss','a_at','e_at','psi_at','retrograde_at_age','HJ_at','retro_at']
    counts=[]
    for (g,t,wide),z in outcomes.groupby(['group','age','B'],sort=False):
        y=x[(x.group==g)&(x.age==t)&(x.B==wide)]
        for label,floor in [('all',0),('qc0_gt10',10)]:
            w=z[z.qc0>floor]
            r=y[y.qc0>floor]
            assert len(r)==w.flip.sum()
            assert len(r)==(r.status=='active').sum()+(r.loss==1).sum()+r.loss.isna().sum()
            counts.append(dict(group=g,age=t,B=wide,subset=label,n=len(w),
                flip=len(r),flip_unknown=w.flip.isna().sum(),draws_flipped=r.id.nunique(),
                crossing_before_flip=(r.t_c10<r.t_flip).sum(),e90_before_flip=(r.t_e90<r.t_flip).sum(),
                flipped_and_first_HJ=r.HJ.sum(),flipped_and_retro_first=r.retro_first.sum(),
                flipped_and_first_unknown=r.HJ.isna().sum(),
                flipped_and_loss=r.loss.sum(),flipped_and_disruption=r.disrupted.sum(),
                flipped_and_escape=r.escaped.sum(),flipped_and_active=(r.status=='active').sum(),
                flipped_and_status_unknown=r.loss.isna().sum(),
                flipped_and_retrograde_at_age=r.retrograde_at_age.sum(),
                flipped_and_retro_HJ_at_age=r.retro_at.sum()))
    return x[columns],pd.DataFrame(counts)


def tidal_scales(captures):
    """Orbit and energy scales only. No model for the deposition or removal of heat."""
    rows=[]
    for g,x in captures.groupby('group',sort=False):
        initial=orbital_inputs(g)
        vectors=(HERE/'inputs'/('rep_states.txt' if g=='rep' else 'states.txt')).read_text().splitlines()
        for r in x.itertuples():
            values=np.fromstring(vectors[r.j],sep=' ')
            assert r.j==values[0] and r.id==initial.iloc[r.j].id
            p=values[9:].reshape(-1,8)
            M,m=p[:2,0]
            R=p[1,1]
            mu=values[6]*(M+m)
            initial_days=2*np.pi*DAY_PER_YEAR/values[7]
            days=2*np.pi*DAY_PER_YEAR*np.sqrt(r.a_first**3/mu)
            assert np.isclose(days,r.period_first_d,rtol=1.e-10)
            # Ratio of the change in the two-body Kepler energy to G m_b^2/R_b.
            energy=(M/m)*R/2*(1/r.a_first-1/3)
            late=(M/m)*R/2*(1/r.a_first-1/.1)
            assert 0<late<energy
            rows.append(dict(group=g,j=r.j,id=r.id,phase=r.phase,B=r.B,star_msun=M,b_msun=m,
                radius_au=R,initial_days=initial_days,period_first_d=days,
                period_fraction=days/OBSERVED_DAYS,period_diff_d=days-OBSERVED_DAYS,
                a_at_observed_period=(mu*(OBSERVED_DAYS/(2*np.pi*DAY_PER_YEAR))**2)**(1/3),
                tau_b_s=r.tau_b_s,tau_A_s=r.tau_A_s,twice_n_tau_first=4*np.pi*r.tau_b_s/(days*86400),
                energy_scale_ratio=energy,energy_scale_ratio_from_point1=late,
                eta_as_sampled=2*r.dmin/r.rdis,eta_from_bound_osculating_q=2*r.qmin/r.rdis,
                margin_per_cent=100*(r.dmin/r.rdis-1.),rmin_in_planet_radii=r.dmin/R,
                first_in_obliquity_band=r.in_psi_interval_first))
    return pd.DataFrame(rows)


def approaches(outcomes,events):
    """Distinguish instantaneous osculating q from a sampled physical approach to A."""
    columns=['group','j','yr','a','e','q','mutual','psi','d','dc','qc']
    z=events.loc[(events['mask'].astype(int)&8)!=0,columns]
    markers=z.rename(columns={col:col+'_e90' for col in columns[2:]})
    x=outcomes[outcomes.qc0>10].copy()
    x['physical_003']=np.where(x.dmin_to_obs<.03,1.,np.where(x.loss.notna(),0.,np.nan))
    # Join markers only to horizons that have actually reached e > 0.9.
    hot=x[x.e90==1].merge(markers,on=['group','j'],how='left',validate='many_to_one')
    assert np.allclose(hot.t_e90,hot.yr_e90,rtol=0,atol=1.e-6)
    assert hot.a_e90.gt(0).all() and hot.e_e90.between(.9-1.e-9,1.).all()
    assert np.allclose(hot.a_e90*(1.-hot.e_e90),hot.q_e90,rtol=1.e-4,atol=1.e-6)
    selected=hot[hot.c_before_e90==1].copy()
    selected['lag_c_e90']=selected.t_e90-selected.t_c10
    selected['lag_e90_loss']=np.where(selected.loss==1,selected.observed_yr-selected.t_e90,np.nan)
    counts=[]
    for (g,t),d in x.groupby(['group','age'],sort=False):
        y=selected[(selected.group==g)&(selected.age==t)]
        counts.append(dict(group=g,age=t,subset='qc0_gt10',**paired(d.sort_values('j'),'physical_003'),
                           ordered0=(y.B==0).sum(),ordered1=(y.B==1).sum(),
                           ordered_wide_e90_1=((y.B==1)&(y.a_e90>10)).sum(),
                           ordered_q03_1=y.loc[y.B==1,'q03'].sum(),
                           ordered_d03_1=y.loc[y.B==1,'physical_003'].sum(),
                           ordered_d03_1_unknown=y.loc[y.B==1,'physical_003'].isna().sum()))
    keep=KEY+['id','phase','B','qc0','t_c10','t_e40','t_e90','a_e90','e_e90',
              'q_e90','d_e90','dc_e90','mutual_e90','psi_e90','qc_e90','t_q03','t_HJ',
              'observed_yr','lag_c_e90','lag_e90_loss','qmin_to_obs','dmin_to_obs',
              'q03','physical_003','status','loss','HJ']
    return selected[keep],pd.DataFrame(counts)


def draw_rows(outcomes,verified):
    """Publish the actual independent blocks, including draws that contribute zero events."""
    order=outcomes.merge(verified[KEY+['HJ_at','retro_at','loss']],on=KEY,
                         how='left',suffixes=('','_agreed'),validate='one_to_one')
    labels=['c10','e40','e90','c_before_e90','flip','compact','HJ','retro_first',
            'loss','disrupted','escaped','HJ_at','HJ_at_agreed','retro_at_agreed','loss_agreed']
    d=order.groupby(['group','age','id','B'],sort=False)
    rows=d.agg(qc0=('qc0','first'),source=('source','first'),phases=('phase','size'),
               earliest_c10=('t_c10','min'),earliest_e90=('t_e90','min'),earliest_HJ=('t_HJ','min'))
    totals=d[labels].sum(min_count=1)
    missing=d[labels].count().rsub(rows.phases,axis=0)
    # Initially interior branches are ineligible rather than censored.
    for k in ('c10','c_before_e90'):
        missing.loc[rows.qc0<=10,k]=np.nan
    return rows.join(totals).join(missing.add_suffix('_unknown')).reset_index()


def loss_history(outcomes, horizon=2_000_000):
    """Direct cumulative losses. Keep paused states in the original denominator.

    An active branch paused at t becomes unknown immediately *after* t.
    The upper curve includes that right-hand limit, with no risk-set division.
    """
    records=[]
    data=outcomes[outcomes.age==horizon].copy()
    assert len(data)>0 and not data.duplicated(['group','j']).any()
    assert data.observed_yr.between(0,horizon).all()
    assert data.loss.dropna().isin([0,1]).all()
    assert data.observed_yr[data.loss.eq(0)].eq(horizon).all()
    data['subset']=np.where(data.qc0>10,'qc0_gt10','qc0_le10')
    for (g,s,B),part in data.groupby(['group','subset','B']):
        times=part.observed_yr
        lost=np.sort(times[part.loss==1])
        paused=np.sort(times[part.loss.isna()])
        marks=sorted({0,horizon,*lost,*paused,*(t for t in (1000,10000,100000,500000,1000000) if t<horizon)})
        for t in marks:
            n=int(np.searchsorted(lost,t,side='right'))
            u=int(np.searchsorted(paused,t,side='right'))
            records.append(dict(group=g,subset=s,B=B,yr=t,pairs=len(part),loss=n,
                                open_after=u,lower=n/len(part),upper_after=(n+u)/len(part)))
    return pd.DataFrame(records)


def cascade(outcomes,agreed,horizon=2_000_000):
    """A stricter timeline and its fates, conditional on the initial c pericentre.

    Count all eligible configurations. Require the inward crossing before even
    moderate excitation. A single accepted step can cross both eccentricities.
    Keep the denominators and first events fixed across the two analyses.
    """
    eligible=outcomes[(outcomes.age==horizon)&(outcomes.qc0>10)].copy()
    keys=KEY+['id','phase','B']
    assert len(eligible)>0 and not eligible.duplicated(KEY).any()
    for k in ('c10','e40','e90','HJ'):
        # The table only applies to a completed first-event census.
        assert eligible[k].isin([0,1]).all()
        assert eligible[k].eq(1).equals(eligible['t_'+k].notna())
        assert eligible['t_'+k].dropna().between(0,horizon).all()
    eligible['early']=(eligible.t_c10<eligible.t_e40)
    eligible['ordered']=eligible.early & (eligible.t_e40<=eligible.t_e90)
    eligible['entered']=eligible.ordered & (eligible.t_e90<eligible.t_HJ)
    cols=['loss','HJ_at','retro_at']
    combined=eligible.drop(columns=cols).merge(agreed[keys+cols],on=keys,how='left',
                                                validate='one_to_one',indicator=True)
    assert combined['_merge'].eq('both').all()
    records=[]
    for mode,table in [('direct',eligible),('combined',combined)]:
        for (g,b),w in table.groupby(['group','B'],sort=False):
            s=w[w.ordered]
            hot=s.HJ_at==1
            lost=s.loss==1
            other=(s.HJ_at==0)&(s.loss==0)
            assert not (hot&lost).any()
            assert not (hot&(s.HJ!=1)).any()
            assert not ((s.retro_at==1)&~hot).any()
            entries=s[s.entered]
            records.append(dict(group=g,age=horizon,B=b,mode=mode,n=len(w),draws=w.id.nunique(),
                crossed=int(w.c10.sum()),c_before_e40=int(w.early.sum()),
                c_before_e90=int((w.t_c10<w.t_e90).sum()),ordered=len(s),
                ordered_draws=s.id.nunique(),loss=int(lost.sum()),other_active=int(other.sum()),
                hot=int(hot.sum()),open=int((~(hot|lost|other)).sum()),
                first_after=len(entries),first_after_draws=entries.id.nunique(),
                first_after_loss=int(entries.loss.eq(1).sum()),
                first_after_hot=int(entries.HJ_at.eq(1).sum()),
                first_after_hot_open=int(entries.HJ_at.isna().sum()),
                first_after_retro_at=int(entries.retro_at.eq(1).sum()),
                first_after_retro_open=int(entries.retro_at.isna().sum())))
    return pd.DataFrame(records)


def run(folder=RESULTS):
    outcomes=read_table(folder/'outcomes.tsv')
    events=read_table(folder/'events.tsv.gz')
    tilted,overview=inclination_events(outcomes,events)
    approach,counts=approaches(outcomes,events)
    save(approach,folder/'approaches.tsv')
    save(counts,folder/'approach_contrasts.tsv')
    save(tilted,folder/'tilts.tsv')
    save(overview,folder/'tilt_summary.tsv')
    save(tidal_scales(read_table(folder/'captures.tsv')),folder/'tidal_scales.tsv')
    agreed=read_table(folder/'agreement_outcomes.tsv')
    save(draw_rows(outcomes,agreed),folder/'draws.tsv')
    save(cascade(outcomes,agreed),folder/'cascade.tsv')
    save(loss_history(outcomes),folder/'loss_history.tsv')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    run(p.parse_args().folder)
