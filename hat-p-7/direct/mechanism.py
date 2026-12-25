"""Diagnostic event order, phase clustering, control and threshold sensitivities."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from analyse import RESULTS, HERE, read_table, paired, save


# Catalog period in days (NASA Exoplanet Archive, HAT-P-7 system overview).
# The obliquity range is the Albrecht-input 68% interval in Lund et al. (2014).
# These comparisons are descriptive and never select a successful simulation.
OBSERVED_DAYS=2.204735417
DAY_PER_YEAR=365.25


def with_motion(records):
    """Use the input mean motion. The printed tidal lag has only 12 significant digits."""
    motions=[]
    for prefix in ('','rep_'):
        lines=(HERE/'inputs'/f'{prefix}states.txt').read_text().splitlines()
        fields=[line.split()[:8] for line in lines]
        assert [int(row[0]) for row in fields]==list(range(192))
        motions.append([float(row[7]) for row in fields])
    j=records.j.to_numpy()
    assert np.all((0<=j)&(j<192))
    n0=np.asarray(motions)[records.group.eq('rep').to_numpy().astype(int),j]
    assert np.all(n0>0)
    return records.assign(n0=n0)


def period_days(row,a):
    return 2.*np.pi*DAY_PER_YEAR/row.n0*(a/3.)**1.5 if a>0 else np.nan


def orbital_inputs(group):
    file=(HERE/'inputs'/'rep_ic.tsv' if group=='rep'
          else HERE.parent/'recheck'/'results'/'initial.tsv')
    data=read_table(file)
    assert len(data)==96
    result=data.iloc[np.arange(192)//2].reset_index(drop=True)
    assert (result.qc>0).all()
    return result


def candidates(records):
    """Quantities evaluated *at* first capture, before any subsequent evolution."""
    latest=records.loc[records.snapshot=='latest'].set_index('j')
    out=[]
    for r in with_motion(records[records.snapshot=='first']).sort_values('j').itertuples():
        end=latest.loc[r.j]
        match=latest.loc[r.j^1]
        assert r.yr==r.t_HJ and r.t_HJ==end.t_HJ and (r.psi>90)==(r.retro_first==1)
        assert r.dmin>=r.rdis and r.in_HJ==1 and 0<=r.t_compact<=r.t_HJ
        assert np.isclose(r.dmin/r.rdis,r.min_d_over_dis,atol=1.e-10)
        if r.qc0>10:
            path='ordered' if 0<=r.t_c10<r.t_e40<r.t_HJ else 'other'
        else:
            path='initially_inside'
        out.append(dict(group=r.group,j=r.j,id=r.id,phase=r.phase,B=r.B,source=r.source,
                        qc0=r.qc0,path=path,t_c10=r.t_c10,t_e40=r.t_e40,t_e90=r.t_e90,
                        t_q03=r.t_q03,t_compact=r.t_compact,t_HJ=r.t_HJ,a_first=r.a,
                        e_first=r.e,psi_first=r.psi,retro_first=int(r.psi>90),dmin=r.dmin,
                        rdis=r.rdis,d_over_rdis=r.min_d_over_dis,eta_limit=2*r.min_d_over_dis,
                        qmin=r.qmin,tcirc_yr=r.t_HJ-r.t_compact,
                        first_exit=end.first_exit,follow_yr=end.yr-r.t_HJ,
                        longest_yr=end.longest_HJ_yr,current_yr=end.current_HJ_yr,
                        end_yr=end.yr,end_state=end.state,end_reason=end.reason,
                        end_a=end.a,end_e=end.e,end_psi=end.psi,
                        period_first_d=period_days(r,r.a),
                        period_end_d=period_days(r,end.a) if end.state=='active' else np.nan,
                        period_ratio_first=period_days(r,r.a)/OBSERVED_DAYS,
                        in_psi_interval_first=int(83.<r.psi<111.),
                        in_psi_interval_end=int(83.<end.psi<111.) if end.in_HJ else np.nan,
                        tau_A_s=r.tau_A*86400.*DAY_PER_YEAR,tau_b_s=r.tau_b*86400.*DAY_PER_YEAR,
                        partner_j=r.j^1,partner_t_HJ=match.t_HJ,partner_end_yr=match.yr,
                        partner_end_state=match.state))
    return out


def ordering(x,latest):
    d=x.sort_values('j').copy()
    assert len(d)==192
    elements=orbital_inputs(d.group.iloc[0])
    assert np.allclose(d.qc0,elements.qc)
    d['period_c']=elements.period.to_numpy()
    d['t_B']=elements.tB.to_numpy()
    d['t_loss']=latest.loc[d.j,'yr'].to_numpy()
    d.loc[d.loss!=1,'t_loss']=np.nan
    d=d[d.qc0>10].copy()
    d['lag_c40_yr']=d.t_e40-d.t_c10
    d['lag_c40_orbits']=d.lag_c40_yr/d.period_c
    d['lag_c90_yr']=d.t_e90-d.t_c10
    d['lag_loss_yr']=d.t_loss-d.t_e90
    d['crossing_tB']=d.t_c10/d.t_B
    d['ordered_loss']=((d.c_before_e90==1)&(d.lag_loss_yr>0)).astype(float)
    d.loc[(d.loss.isna() & (d.c_before_e90!=0)) | (d.c_before_e90.isna() & (d.loss!=0)),
          'ordered_loss']=np.nan
    d['ordered_HJ']=((d.c_before_e40==1)&(d.t_HJ>d.t_e40)).astype(float)
    d.loc[(d.HJ.isna() & (d.c_before_e40!=0)) | (d.c_before_e40.isna() & (d.HJ!=0)),
          'ordered_HJ']=np.nan
    d['c_only']=((d.c10==1)&(d.e40==0)).astype(float)
    d.loc[(d.c10.isna() & (d.e40!=1)) | (d.e40.isna() & (d.c10!=0)),'c_only']=np.nan
    d['well_separated']=((d.c_before_e40==1)&(d.lag_c40_orbits>=10)).astype(float)
    d.loc[d.c_before_e40.isna(),'well_separated']=np.nan
    return d


def chronology(d):
    out=[]
    for B,g in d.groupby('B'):
        v=g[g.c_before_e40==1]
        k=g[g.ordered_loss==1]
        out.append(dict(group=g.group.iloc[0],age=g.age.iloc[0],B=B,eligible=len(g),
            crossings=int(g.c10.sum()),crossing_unknown=g.c10.isna().sum(),
            c_then_e40=len(v),e40_then_c=int(g.e40_before_c.sum()),
            c_then_e90=int(g.c_before_e90.sum()),c_then_e90_then_loss=len(k),
            loss_unknown=g.ordered_loss.isna().sum(),disrupted=int(k.disrupted.sum()),
            escaped=int(k.escaped.sum()),c_then_e40_then_HJ=int(g.ordered_HJ.sum()),
            HJ_unknown=g.ordered_HJ.isna().sum(),min_lead_yr=v.lag_c40_yr.min(),
            median_lead_yr=v.lag_c40_yr.median(),max_lead_yr=v.lag_c40_yr.max(),
            min_lead_orbits=v.lag_c40_orbits.min(),median_lead_orbits=v.lag_c40_orbits.median(),
            median_to_loss_yr=k.lag_loss_yr.median(),
            median_crossing_tB=g.crossing_tB.dropna().median()))
    return out


def tolerance_table(x,records):
    """Change only A's hard failure radius, with no dynamics outside that radius changed."""
    first=records[records.snapshot=='first'].set_index('j').min_d_over_dis
    rows=[]
    d=x.sort_values('j').copy()
    # The measured closest separation before the relevant event is sufficient
    # for larger absorbing thresholds. A smaller threshold would require a new run.
    first_min=np.where(d.HJ==1,d.j.map(first),d.min_d_over_dis_to_obs)
    assert np.isfinite(first_min).all()
    for eta in [2.,2.05,2.1,2.2,2.7]:
        for k in ('HJ','HJ_at'):
            pre=first_min if k=='HJ' else d.min_d_over_dis_to_obs.to_numpy()
            keep=pre>=eta/2
            adjusted=d[k].where(keep,0.)
            if eta==2.:
                assert np.allclose(adjusted.to_numpy(),d[k].to_numpy(),equal_nan=True)
            rows.append(dict(group=d.group.iloc[0],age=d.age.iloc[0],eta=eta,
                             **paired(d.assign(**{k:adjusted}),k)))
    return rows


def controls(table,ctl):
    ctl=ctl.sort_values('j').reset_index(drop=True)
    assert len(ctl)==192 and np.array_equal(ctl.j,np.arange(192))
    assert np.allclose(ctl.qc0,ctl.qstart,rtol=0.,atol=1.e-10)
    assert (ctl.dE_E<1.e-8).all()
    assert (ctl.eps==1.e-10).all()
    assert np.all((ctl.t_c3==ctl.yr)|(ctl.yr>=table.age.max()))
    assert (ctl.qmin<=ctl.qstart+1.e-8).all()
    for lower,upper in zip(('t_c3','t_c65','t_c8','t_c9'),('t_c65','t_c8','t_c9','t_c10')):
        mask=ctl[lower]>=0
        assert (ctl[upper][mask]>=0).all() and (ctl[lower][mask]>=ctl[upper][mask]).all()
    out=[]; comparisons=[]
    for T in sorted(table.age.unique()):
        for level,name in [(10,'c10'),(9,'c9'),(8,'c8'),(6.5,'c65'),(3,'c3')]:
            eligible=ctl[ctl.qc0>level].copy()
            t=eligible['t_'+name]
            eligible[name]=((t>=0)&(t<=T)).astype(int)
            out.append(dict(group='point_mass',age=T,start_gt_au=level,**paired(eligible,name)))
            if level!=10: continue
            for g,x in table[(table.age==T)&(table.group!='rep')].groupby('group'):
                full=x.set_index('j').loc[eligible.j]
                assert np.array_equal(full.id,eligible.id) and np.allclose(full.qc0,eligible.qc0)
                for B in [0,1]:
                    mask=(eligible.B==B)
                    av=eligible.loc[mask,'c10']
                    bv=full.loc[mask,'c10']
                    both=(av==1)&(bv==1)
                    delay=(full.loc[both[both].index,'t_c10']-eligible.loc[both[both].index,'t_c10'])
                    comparisons.append(dict(group=g,age=T,B=B,n=len(av),both=both.sum(),
                        point_only=((av==1)&(bv==0)).sum(),full_only=((av==0)&(bv==1)).sum(),
                        neither=((av==0)&(bv==0)).sum(),unknown=bv.isna().sum(),
                        median_delay_yr=delay.median(),max_abs_delay_yr=delay.abs().max()))
    return pd.DataFrame(out),pd.DataFrame(comparisons)


def run(folder=RESULTS):
    outcomes=read_table(folder/'outcomes.tsv')
    cap=[]; times=[]; extra=[]; threshold=[]; paths=[]
    for g,data in outcomes.groupby('group',sort=False):
        r=read_table(folder/f'{g}_snapshots.tsv.gz')
        last=r.loc[r.snapshot=='latest'].set_index('j')
        cap.extend(candidates(r))
        for T,x in data.groupby('age'):
            d=ordering(x,last)
            times.extend(chronology(d))
            paths.append(d[['group','age','j','id','phase','B','qc0','period_c','t_B',
                            't_c10','t_e40','t_e90','t_loss','t_HJ','status','ordered_loss',
                            'ordered_HJ','lag_c40_yr','lag_c40_orbits','lag_loss_yr']])
            for k in ('ordered_loss','ordered_HJ','well_separated','c_only'):
                extra.append(dict(group=g,age=T,subset='qc0_gt10',**paired(d,k)))
            threshold.extend(tolerance_table(x,r))
    save(pd.DataFrame(cap),folder/'captures.tsv')
    save(pd.DataFrame(times),folder/'sequence.tsv')
    save(pd.DataFrame(extra),folder/'ordered_contrasts.tsv')
    save(pd.concat(paths,ignore_index=True),folder/'order.tsv')
    save(pd.DataFrame(threshold),folder/'disruption_sensitivity.tsv')
    if (folder/'control.tsv').exists():
        block,check=controls(outcomes,read_table(folder/'control.tsv'))
        save(block,folder/'control_contrasts.tsv')
        save(check,folder/'control_agreement.tsv')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    args=p.parse_args()
    run(args.folder)
