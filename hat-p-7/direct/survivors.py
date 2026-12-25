"""At a fixed age, how similar are the surviving planets to HAT-P-7 b?

This descriptive comparison never changes the classification. Keep a period
and a true obliquity for each numerical solution. Do not average solutions.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from analyse import LOSS, RESULTS, read_table, save
from continuation import SCALES, load_split, read_bridges
from mechanism import OBSERVED_DAYS,period_days,with_motion


def describe(age,entry,agreed,positions,history,ref):
    assert entry.t_HJ<=age
    source=agreed.HJ_at_source
    label=('loss' if agreed.loss==1 else 'hot' if agreed.HJ_at==1 else
           'outside' if agreed.HJ_at==0 else 'open')
    row=dict(group=entry.group,j=entry.j,id=entry.id,phase=entry.phase,B=entry.B,age=age,
             t_HJ=entry.t_HJ,period_first_d=entry.period_first_d,psi_first=entry.psi_first,
             HJ_at_source=source,loss_source=agreed.loss_source,outcome=label,
             retro_at=agreed.retro_at,observed_period_d=OBSERVED_DAYS)
    limits=[]
    for n in SCALES:
        key=(entry.group,entry.j,n)
        state=positions.loc[entry.group,age,entry.j,n]
        p=angle=np.nan
        lost=np.nan
        if state.HJ_at==1:
            assert state.loss==0 and 0<state.a_at<.1 and 0<=state.e_at<.1
            p=period_days(ref,state.a_at)
            angle=state.psi_at
            assert np.isfinite(p+angle)
            limits.append(83.<angle<111.)
        if state.loss==1:
            if state.source=='IAS15':
                assert ref.state in LOSS
                lost=ref.yr
            else:
                record=history.loc[key]
                assert record.last_state in LOSS and record.last_method=='IAS15'
                lost=record.last_yr
            assert entry.t_HJ<=lost<=age
        row.update({f'source_{n}':state.source,f'period_d_{n}':p,f'psi_deg_{n}':angle,
                    f'delta_period_pct_{n}':100.*(p/OBSERVED_DAYS-1.),f'loss_yr_{n}':lost})
    row['in_psi_interval']=int(limits[0]) if len(limits)==2 and limits[0]==limits[1] else np.nan
    if label=='hot':
        assert len(limits)==2
        row['period_gap_d']=abs(row['period_d_16']-row['period_d_32'])
        row['psi_gap_deg']=abs(row['psi_deg_16']-row['psi_deg_32'])
    if label=='loss':
        assert np.isfinite(row['loss_yr_16']+row['loss_yr_32'])
        row['loss_gap_yr']=abs(row['loss_yr_16']-row['loss_yr_32'])
    return row


def nearest(samples,first,ref):
    """Minimize the period residual on the saved grid, retaining the simultaneous tilt."""
    rows=samples.sort_values('yr',kind='stable').drop_duplicates('yr',keep='last')
    rows=rows[rows.yr.ge(first-1.e-6)&rows.a.gt(0)&rows.a.lt(.1)&rows.e.ge(0)&rows.e.lt(.1)]
    assert np.isfinite(rows[['yr','a','e','psi']].to_numpy()).all()
    assert rows.psi.between(0,180).all()
    result={}
    for prefix,x in [('',rows),('band_',rows[rows.psi.gt(83.)&rows.psi.lt(111.)])]:
        result[prefix+'times']=len(x)
        if not len(x):
            for field in ['yr','a','e','period_d','psi_deg','delta_pct']:
                result[prefix+field]=np.nan
            continue
        periods=np.array([period_days(ref,v) for v in x.a])
        idx=np.argmin(abs(periods-OBSERVED_DAYS))
        q=x.iloc[idx]
        for field,value in dict(yr=q.yr,a=q.a,e=q.e,period_d=periods[idx],psi_deg=q.psi,
                                delta_pct=100.*(periods[idx]/OBSERVED_DAYS-1)).items():
            result[prefix+field]=value
    return result


def sampled(folder,entries,ref,history):
    """Sparse evidence only. No interpolation, pooling of step sizes or continuous-time claim."""
    traces=read_table(folder/'traces.tsv.gz')
    split=load_split(folder)
    bridges=read_bridges(folder,split)
    fields=['yr','a','e','psi']
    rows=[]
    for v in entries.itertuples():
        g,j=v.group,v.j
        meta=dict(group=g,j=j,id=v.id,phase=v.phase,B=v.B,t_HJ=v.t_HJ)
        x=traces[(traces.group==g)&(traces.j==j)]
        # Use the unrounded event and pause elements in place of the trace copies.
        inside=(x.yr>v.t_HJ+1.e-6)&(x.yr<v.end_yr-1.e-6)
        exact=pd.DataFrame([[v.t_HJ,v.a_first,v.e_first,v.psi_first],
                            [v.end_yr,v.end_a,v.end_e,v.end_psi]],columns=fields)
        primary=pd.concat([x.loc[inside,fields],exact],ignore_index=True)
        base=ref.loc[g,j]
        assert base.state=='active' and base.reason=='post_capture'
        match=nearest(primary,v.t_HJ,base)
        assert match['times']>=1 and abs(match['delta_pct'])<=abs(100*(v.period_ratio_first-1))+1.e-7
        rows.append(dict(**meta,series='direct',**match))
        for n in SCALES:
            key=g,j,n
            if key not in history.index or history.loc[key,'overlap_passed']!=1:
                continue
            s=split[(split.group==g)&(split.j==j)&(split.resolution==n)][fields]
            b=bridges.get(key)
            if b is not None:
                # Do not classify the elements at a physical loss as a live planet.
                s=pd.concat([s,b.loc[b.state.eq('active'),fields]],ignore_index=True)
            rows.append(dict(**meta,series=f'follow{n}',**nearest(s,v.t_HJ,base)))
    return pd.DataFrame(rows)


def run(folder=RESULTS):
    entries=read_table(folder/'captures.tsv')
    outcomes=read_table(folder/'agreement_outcomes.tsv')
    positions=read_table(folder/'continued_outcomes.tsv').set_index(['group','age','j','resolution'])
    history=read_table(folder/'continuation_history.tsv').set_index(['group','j','resolution'])
    ref=with_motion(read_table(folder/'latest.tsv')).set_index(['group','j'])
    records=[]
    assert ref.index.is_unique and positions.index.is_unique and history.index.is_unique
    for e in entries.itertuples():
        v=outcomes[(outcomes.group==e.group)&(outcomes.j==e.j)&(outcomes.age>=e.t_HJ)]
        for r in v.itertuples():
            records.append(describe(r.age,e,r,positions,history,ref.loc[e.group,e.j]))
    result=pd.DataFrame(records)
    assert not result.duplicated(['group','age','j']).any()
    for (g,t),w in outcomes.groupby(['group','age']):
        hot=set(w.j[w.HJ_at==1])
        rows=result[(result.group==g)&(result.age==t)]
        assert set(rows.j[rows.outcome=='hot'])==hot
    save(result,folder/'survivors.tsv')
    save(sampled(folder,entries,ref,history),folder/'sampled_matches.tsv')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    args=p.parse_args()
    d=run(args.folder)
    print(d[d.age==2000000].groupby(['group','B','outcome']).size())
