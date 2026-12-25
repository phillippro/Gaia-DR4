"""Keep IAS15-only and split/IAS15 survival results in different tables.

A guard or a wall-time stop never determines survival. A stopped split solution
can be resolved with an IAS15 segment starting at the last accepted checkpoint.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from analyse import read_table, save, AGES, RESULTS, LOSS, paired, SETTINGS


KEYS=['group','j','resolution']
SCALES=(16,32)
MEASURES=['a','e','psi','wA','wb','qc']
# These are interpretation checks for numerical overlap. They do not relax the
# actual planet criterion of a < 0.1 and e < 0.1.
AGE_MATCH=.001
A_OVERLAP=1.e-3   # relative
E_OVERLAP=.001
PSI_OVERLAP=.1    # degrees


def split_tables(folder):
    """Combine disjoint computation sites, keeping both original files."""
    data=read_table(folder/'continuations.tsv.gz')
    other=folder/'local_continuations.tsv.gz'
    if other.exists():
        local=read_table(other)
        assert set(local.group)=={'full'} and set(local.j)<={13,110,111,147}
        assert not set(data.groupby(KEYS).groups).intersection(local.groupby(KEYS).groups)
        data=pd.concat([data,local],ignore_index=True)
    return data


def load_split(folder):
    data=split_tables(folder)
    assert set(data.resolution)<=set(SCALES)
    assert data.segment.str.fullmatch(r'check|back(?:[2-9]|[1-9][0-9]+)m(?:16|32)').all()
    data['leg']=pd.to_numeric(data.segment.str.extract(r'back(\d+)m')[0]).fillna(1).astype(int)
    data=data.sort_values(KEYS+['leg','yr'],kind='stable').reset_index(drop=True)
    assert np.isfinite(data.select_dtypes('number').to_numpy()).all()
    for (g,j,n),s in data.groupby(KEYS):
        assert s.t_HJ.nunique()==1 and s.yr.is_monotonic_increasing
        assert sorted(s.leg.unique())==list(range(1,int(s.leg.max())+1))
    for (g,j,n,leg),s in data.groupby(KEYS+['leg']):
        assert set(s.reason)<=set(['anchor','sample','budget','end','guard_b','guard_c','guard_B','midpoint_failed'])
        assert s.yr.is_monotonic_increasing and s.steps.is_monotonic_increasing
        assert s.iloc[0].reason=='anchor' and s.t_HJ.nunique()==1
        tag='check' if leg==1 else f'back{leg}m{n}'
        assert set(s.segment)=={tag}
        anchor=folder/'anchors'/f'{g}_{j:03d}_{tag}.txt'
        top=anchor.read_text().splitlines()[0].split()
        assert int(top[0])==j and abs(s.yr.iloc[0]-float(top[2]))<1.e-6
        assert float(top[7])==s.t_HJ.iloc[0] and int(top[9])==1
        eps,Qp,gr=SETTINGS[g]
        assert (float(top[5]),float(top[6]),-int(top[8]))==(eps,Qp,gr)
        assert (s.a>0).all() and (s.a<.1).all() and (s.e>=0).all() and (s.e<.22).all()
        assert (s.dmin>0).all() and (s.qc>0).all()
        assert s.dmin.is_monotonic_decreasing and s.emax.is_monotonic_increasing
        assert (s.emax+1.e-5>=s.e).all()
        assert (s.max_dL_Lb+1.e-11>=s.dL_Lb).all()
        assert (s.mean_iter[s.steps>0].between(2,8)).all()
        guarded=s.reason.isin(['guard_c','guard_b','guard_B','midpoint_failed'])
        assert not guarded.iloc[:-1].any()
        assert (s.reason=='anchor').sum()==1
    return data


def compare(split,latest):
    """Compare elements at the primary post-capture pause and at paired split points."""
    overlap=[];steps=[]
    for (g,j),x in split.groupby(['group','j']):
        end=latest.loc[(g,j)]
        assert abs(x.t_HJ.iloc[0]-end.t_HJ)<1.e-6
        if end.reason=='post_capture':
            assert 0<=end.yr-end.t_HJ-1.e4+1.e-6<AGE_MATCH
            for n,v in x.groupby('resolution'):
                matched=v.loc[(v.yr-end.yr).abs()<AGE_MATCH]
                if matched.empty: continue
                y=matched.iloc[-1]
                delta={'d_'+k:abs(end[k]-y[k]) for k in MEASURES}
                rel=delta['d_a']/abs(end.a)
                passes=(rel<A_OVERLAP and delta['d_e']<E_OVERLAP and
                        delta['d_psi']<PSI_OVERLAP and bool(end.in_HJ)==(y.e<.1))
                overlap.append(dict(group=g,j=j,resolution=n,t_HJ=end.t_HJ,ias_yr=end.yr,
                                    split_yr=y.yr,relative_delta_a=rel,**delta,passes=int(passes)))
        a,b=[x[x.resolution==n].drop_duplicates('yr',keep='last').set_index('yr') for n in SCALES]
        for t in sorted(set(a.index)&set(b.index)):
            u,v=a.loc[t],b.loc[t]
            delta={'d_'+k:abs(u[k]-v[k]) for k in MEASURES}
            steps.append(dict(group=g,j=j,yr=t,t_HJ=u.t_HJ,relative_delta_a=delta['d_a']/v.a,
                              **delta,HJ16=int(u.e<.1),HJ32=int(v.e<.1),
                              retro16=int(u.e<.1 and u.psi>90),retro32=int(v.e<.1 and v.psi>90)))
    return pd.DataFrame(overlap),pd.DataFrame(steps)


def read_bridges(folder,split):
    bridges={}
    for (group,n,leg),s in split.groupby(['group','resolution','leg']):
        suffix='' if leg==1 else f'x{leg}'
        name=f'bridge{group}{n}{suffix}'
        files=[folder/f'{p}{name}_snapshots.tsv.gz' for p in ('','local_')]
        tables=[read_table(path) for path in files if path.exists()]
        if not tables: continue
        r=pd.concat(tables,ignore_index=True)
        assert set(r.group)=={name}
        for j,x in r.groupby('j'):
            end=s[s.j==j].iloc[-1]
            assert not x.snapshot.duplicated().any()
            start=x[x.snapshot=='handoff'].iloc[0]
            assert end.reason in ('guard_c','guard_b','guard_B','midpoint_failed')
            assert abs(start.yr-end.yr)<1.e-6 and abs(start.a-end.a)<1.e-9
            assert abs(start.e-end.e)<1.e-8 and abs(start.psi-end.psi)<1.e-6
            assert (start.eps,start.Qp,start.gr)==SETTINGS[group]
            assert abs(start.t_HJ-end.t_HJ)<1.e-6
            assert (x.ias_warnings==0).all() and (x.state!='failed').all()
            last=x.loc[x.snapshot=='latest'].iloc[0]
            assert start.yr==x.yr.min() and last.yr==x.yr.max()
            anchor=folder/'anchors'/f'{group}_{j:03d}_guard{n}{suffix}.txt'
            header=anchor.read_text().splitlines()[0].split()
            assert int(header[0])==j and float(header[2])==start.yr
            assert -int(header[8])==start.gr and int(header[9])==start.in_HJ
            bridges.setdefault((group,j,n),[]).append(x.assign(leg=leg))
    bridges={k:pd.concat(v,ignore_index=True) for k,v in bridges.items()}
    for (g,j,n,leg),s in split[split.leg>1].groupby(KEYS+['leg']):
        previous=bridges[g,j,n]
        x=previous[(previous.leg==leg-1)&(previous.snapshot=='latest')].iloc[0]
        y=s.iloc[0]
        assert x.reason=='budget' and x.in_HJ==1 and abs(x.yr-y.yr)<1.e-6
        assert abs(x.a-y.a)<1.e-9 and abs(x.e-y.e)<1.e-8 and abs(x.psi-y.psi)<1.e-6
    return bridges


def classify(series,bridge,T):
    """An exact split sample or a physical IAS15 terminal event at/before T is required."""
    sample=series[series.yr==T]
    if len(sample):
        point=sample.iloc[-1]
        return 'split',int(point.a<.1 and point.e<.1),0,point.a,point.e,point.psi
    if bridge is not None:
        end=bridge.loc[bridge.snapshot=='latest'].sort_values('yr').iloc[-1]
        if end.state in LOSS and end.yr<=T:
            return 'split_then_'+end.state,0,1,np.nan,np.nan,np.nan
        state=bridge.loc[bridge.snapshot==f'age{T}']
        if len(state):
            assert len(state)==1
            point=state.iloc[0]
            return 'split_then_IAS15',int(point.in_HJ),0,point.a,point.e,point.psi
    return None


def returns_table(split,bridges):
    """Quantities restricted to each return to IAS15, including unsuccessful or unfinished legs."""
    rows=[]
    for (g,j,n,leg),part in split.groupby(KEYS+['leg']):
        stop=part.iloc[-1]
        if not (stop.reason.startswith('guard_') or stop.reason=='midpoint_failed'):
            continue
        rec=dict(group=g,j=j,resolution=n,leg=leg,trigger=stop.reason,yr_start=stop.yr,
                 a_start=stop.a,e_start=stop.e,qc_start=stop.qc,psi_start=stop.psi,
                 state='unresolved',reason='no_return')
        history=bridges.get((g,j,n))
        if history is not None and leg in history.leg.values:
            last=history[(history.leg==leg)&(history.snapshot=='latest')].iloc[0]
            rec.update(state=last.state,reason=last.reason,yr_end=last.yr,
                       duration_yr=last.yr-stop.yr,a_end=last.a,e_end=last.e,qc_end=last.qc,
                       psi_end=last.psi,rdis=last.rdis,dmin=last.dmin,dmin_c=last.dmin_c,
                       qmin=last.qmin,emax=last.emax,qcmin=last.qcmin,psi_max=last.psi_max,
                       first_exit=last.first_exit if last.first_exit>=0 else np.nan,
                       steps=last.steps,warnings=last.ias_warnings,cpu_s=last.cpu_s)
        rows.append(rec)
    return pd.DataFrame(rows)


def counts_by_age(outcomes,agreed,extended):
    """Make a compact census without turning a first entry into an age-specific outcome."""
    key=['group','age','j']
    both=extended.pivot(index=key,columns='resolution',values='source').reindex(columns=SCALES)
    new=agreed.set_index(key)
    direct=outcomes.set_index(key)
    assert new.index.is_unique and direct.index.is_unique
    assert direct.index.symmetric_difference(new.index).empty
    rows=[]
    for mode,x in [('direct',direct),('combined',new)]:
        z=x[['B','HJ_at','loss','retro_at']].copy()
        z['cause']=direct.status
        if mode=='combined':
            extra=z[(z.loss==1)&direct.loss.isna()]
            for k in extra.index:
                causes=[s.removeprefix('split_then_') for s in both.loc[k]]
                assert set(causes)<=LOSS
                # Disagreement about the type of loss need not imply disagreement about loss itself.
                z.at[k,'cause']=causes[0] if causes[0]==causes[1] else 'cause_open'
        z['first']=direct.HJ
        z['retro_first']=direct.retro_first
        for (g,age,B),s in z.reset_index().groupby(['group','age','B'],sort=False):
            lost=s.loss==1
            hot=s.HJ_at==1
            other=(s.HJ_at==0)&(s.loss==0)
            unknown=~(hot|other|lost)
            assert not (hot&lost).any()
            causes=s.loc[lost,'cause'].value_counts()
            assert set(causes.index)<=LOSS|{'cause_open'}
            assert lost.sum()+hot.sum()+other.sum()+unknown.sum()==len(s)
            rows.append(dict(group=g,age=age,B=B,mode=mode,n=len(s),
                             hot=hot.sum(),other_active=other.sum(),loss=lost.sum(),open=unknown.sum(),
                             **{k:causes.get(k,0) for k in sorted(LOSS|{'cause_open'})},
                             failed=(s.cause=='failed').sum(),stellar_encounter=(s.cause=='stellar_encounter').sum(),
                             first_HJ=s['first'].sum(),first_open=s['first'].isna().sum(),
                             first_retro=s.retro_first.sum(),retro_at=s.retro_at.sum(),
                             retro_at_open=s.retro_at.isna().sum()))
    return pd.DataFrame(rows).sort_values(['group','age','mode','B'])


def evaluate(outcomes,split,overlap,bridges):
    indexed={key:data for key,data in split.groupby(KEYS)}
    valid={}
    if not overlap.empty:
        valid={k:bool(v.passes.min()) for k,v in overlap.groupby(['group','j','resolution'])}
    segments=[]; results=[]
    for (g,T),base in outcomes.groupby(['group','age'],sort=False):
        if g not in split.group.values: continue
        for n in SCALES:
            rows=[]
            for r in base.sort_values('j').itertuples():
                source='IAS15' if np.isfinite(r.HJ_at) else 'unresolved'
                hot,loss,a,e,psi=r.HJ_at,r.loss,r.a_at,r.e_at,r.psi_at
                key=(g,r.j,n)
                if source=='unresolved' and r.HJ==1 and key in indexed and valid.get(key,False):
                    state=classify(indexed[key],bridges.get(key),T)
                    if state is not None: source,hot,loss,a,e,psi=state
                retro=0 if hot==0 else int(psi>90) if hot==1 else np.nan
                rows.append(dict(group=g,age=T,j=r.j,B=r.B,id=r.id,phase=r.phase,resolution=n,
                                 source=source,HJ_at=hot,retro_at=retro,loss=loss,a_at=a,e_at=e,psi_at=psi))
            x=pd.DataFrame(rows)
            for criterion in ('HJ_at','retro_at','loss'):
                results.append(dict(group=g,age=T,resolution=n,**paired(x,criterion)))
            segments.extend(rows)
    return pd.DataFrame(segments),pd.DataFrame(results)


def reconcile(outcomes,extended):
    """Count an extension only when both validated resolutions agree on that endpoint."""
    keys=['group','age','j']
    cols=['HJ_at','retro_at','loss']
    base=outcomes[keys+['id','phase','B','qc0']+cols].set_index(keys)
    assert base.index.is_unique
    x=extended.set_index(keys+['resolution'])
    assert x.index.is_unique and set(x.index.get_level_values('resolution'))<=set(SCALES)
    assert not len(x.index.droplevel('resolution').difference(base.index))
    aligned=[]
    for n in SCALES:
        sample=x[x.index.get_level_values('resolution')==n].droplevel('resolution')
        # Ages lacking a split run keep the unmodified direct values.
        aligned.append(sample[cols].reindex(base.index))
    result=base.copy()
    left,right=aligned
    for k in cols:
        seen=base[k].notna()
        for v in aligned:
            assert (base[k]==v[k])[seen & v[k].notna()].all()
            assert v[k].dropna().isin([0,1]).all()
        ready=~seen & left[k].notna() & right[k].notna()
        confirmed=ready & (left[k]==right[k])
        result[k]=base[k].where(~confirmed,left[k])
        result[k+'_source']=np.select(
            [seen,confirmed,ready],['IAS15','agreed','disagreement'],default='unresolved')
    assert not ((result.HJ_at==1)&(result.loss==1)).any()
    assert not ((result.retro_at==1)&(result.HJ_at!=1)).any()
    result=result.reset_index()
    summaries=[]
    for (g,t),z in result.groupby(['group','age'],sort=False):
        for subset,mask in [('all',z.qc0>0),('qc0_gt10',z.qc0>10),('qc0_le10',z.qc0<=10)]:
            sample=z.loc[mask].sort_values('j')
            if not len(sample): continue
            for k in cols:
                counts=sample[k+'_source'].value_counts()
                summaries.append(dict(group=g,age=t,subset=subset,
                                      direct=counts.get('IAS15',0),agreed=counts.get('agreed',0),
                                      disagree=counts.get('disagreement',0),
                                      unresolved=counts.get('unresolved',0),**paired(sample,k)))
    return result,pd.DataFrame(summaries)


def monitored_span(s,bridge,stop,state):
    """From the saved compact orbit until the first recorded exit, or the observation limit."""
    first=s.yr.iloc[0]
    assert s.a.iloc[0]<.1 and s.e.iloc[0]<.1
    # first_out records the mid-kick checks, including those between written samples.
    detected=list(s.first_out[s.first_out>=0])
    detected.extend(s.yr[(s.e>=.1)|(s.a>=.1)])
    if bridge is not None:
        detected.extend(bridge.first_exit[bridge.first_exit>=0])
    if state in LOSS: detected.append(stop)
    assert all(first<=t<=stop for t in detected)
    t=min(detected) if detected else stop
    label=('observation_end' if not detected else 'physical_loss'
           if state in LOSS and t==stop else 'orbit_exit')
    return dict(first_exit_after_anchor=t if detected else np.nan,
                monitored_span_yr=t-first,span_end=label)


def histories(split,overlap,bridges):
    """One row per actual trajectory and step size. Do not silently merge endpoints."""
    checks=overlap.set_index(KEYS) if len(overlap) else None
    out=[]
    for key,s in split.groupby(KEYS):
        g,j,n=key
        bridge=bridges.get(key)
        start=s.iloc[0]
        last=s.iloc[-1]
        checked=checks is not None and key in checks.index
        valid=checked and bool(checks.loc[key,'passes'])
        v=dict(group=g,j=j,B=j%2,resolution=n,t_HJ=start.t_HJ,anchor_yr=start.yr,
               anchor_a=start.a,anchor_e=start.e,anchor_psi=start.psi,
               overlap_checked=int(checked),overlap_passed=int(valid),split_legs=int(s.leg.max()),
               split_steps=int(s.groupby('leg').steps.max().sum()),max_split_dL_Lb=s.max_dL_Lb.max(),
               guard_count=int(s.reason.str.startswith('guard').sum()+(s.reason=='midpoint_failed').sum()),
               ias_legs=0 if bridge is None else bridge.leg.nunique(),last_method='split',last_yr=last.yr,
               last_state=last.reason,last_a=last.a,last_e=last.e,last_psi=last.psi)
        if bridge is not None:
            terminal=bridge[bridge.snapshot=='latest'].sort_values('yr').iloc[-1]
            if terminal.yr>last.yr:
                v.update(last_method='IAS15',last_yr=terminal.yr,last_state=terminal.state
                         if terminal.state!='active' else terminal.reason,last_a=terminal.a,
                         last_e=terminal.e,last_psi=terminal.psi)
        v.update(monitored_span(s,bridge,v['last_yr'],v['last_state']))
        for age in AGES:
            t=str(age)
            if age<start.t_HJ: continue
            result=classify(s,bridge,age) if valid else None
            v['at_'+t]='unresolved'
            if result:
                source,hot,loss,a,e,psi=result
                v['at_'+t]='loss' if loss else 'non_HJ' if not hot else 'retrograde' if psi>90 else 'prograde'
                v['source_'+t]=source
                v['a_'+t]=a
                v['e_'+t]=e
                v['psi_'+t]=psi
        out.append(v)
    return pd.DataFrame(out)


def run(folder=RESULTS):
    outcomes=read_table(folder/'outcomes.tsv')
    latest=read_table(folder/'latest.tsv').set_index(['group','j'])
    split=load_split(folder)
    overlap,steps=compare(split,latest)
    bridges=read_bridges(folder,split)
    rows,results=evaluate(outcomes,split,overlap,bridges)
    agreed,summary=reconcile(outcomes,rows)
    save(overlap,folder/'overlap.tsv')
    save(steps,folder/'step_comparison.tsv')
    save(histories(split,overlap,bridges),folder/'continuation_history.tsv')
    save(returns_table(split,bridges),folder/'returns.tsv')
    save(rows,folder/'continued_outcomes.tsv')
    save(results,folder/'continued_contrasts.tsv')
    save(agreed,folder/'agreement_outcomes.tsv')
    save(summary,folder/'agreement_contrasts.tsv')
    if len(overlap):
        print('Overlaps checked',len(overlap),'passing',overlap.passes.sum())
        print('Maxima',overlap[['relative_delta_a','d_e','d_psi']].max().to_dict())
    if len(steps):
        print('Common split samples',len(steps),'classification changes',(steps.HJ16!=steps.HJ32).sum())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    args=p.parse_args()
    run(args.folder)
