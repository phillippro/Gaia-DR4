"""One row per matched starting configuration at the primary age, separately for each model."""
from pathlib import Path
import argparse
import pandas as pd
from analyse import LOSS, RESULTS, SETTINGS, read_table, save

AGE=2_000_000
KEY=['group','age','j']
MEASURES=['j','outcome','direct','direct_until_yr','t_c10','t_e90','t_HJ','psi_first']


def state(row,causes):
    """A missing age remains open. A loss can be certain even if its cause is not."""
    if row.loss==1:
        assert row.HJ_at==0 and len(causes) and set(causes)<=LOSS
        return causes[0] if len(set(causes))==1 else 'cause_open'
    if row.HJ_at==1:
        assert row.loss==0
        if pd.isna(row.retro_at):
            return 'hot_tilt_open'
        return 'hot_retrograde' if row.retro_at==1 else 'hot_prograde'
    if row.HJ_at==row.loss==0:
        return 'other_active'
    return 'open'


def join(branches):
    """Match by configuration and verify the two branches had identical starting metadata."""
    key=['group','age','id','phase','source','qc0']
    assert branches.B.isin([0,1]).all() and (branches.j%2==branches.B).all()
    assert not branches.duplicated(['group','age','id','phase','B']).any()
    x,y=[branches.loc[branches.B.eq(b),key+MEASURES] for b in [0,1]]
    pairs=x.merge(y,how='outer',on=key,suffixes=('_0','_1'),indicator=True,validate='1:1')
    assert pairs._merge.eq('both').all() and (pairs.j_0+1==pairs.j_1).all()
    return pairs[key+[f'{k}_{b}' for k in MEASURES for b in [0,1]]].sort_values(['group','j_0'])


def build(direct,agreed,continued):
    direct=direct[direct.age==AGE].set_index(KEY)
    agreed=agreed[agreed.age==AGE].set_index(KEY)
    assert direct.index.is_unique and agreed.index.is_unique
    assert direct.index.symmetric_difference(agreed.index).empty
    sources=continued[continued.age==AGE].pivot(index=KEY,columns='resolution',values='source')
    records=[]
    for row in direct.reset_index().itertuples():
        k=row.group,row.age,row.j
        new=agreed.loc[k]
        assert (row.id,row.phase,row.B,row.qc0)==(new.id,new.phase,new.B,new.qc0)
        direct_status=state(row,[row.status])
        causes=[row.status]
        if new.loss==1 and pd.isna(row.loss):
            assert new.loss_source=='agreed'
            causes=[sources.at[k,n].removeprefix('split_then_') for n in (16,32)]
        outcome=state(new,causes)
        if direct_status not in {'open','hot_tilt_open'}:
            assert direct_status==outcome
        records.append(dict(group=row.group,age=row.age,id=row.id,phase=row.phase,B=row.B,
                            j=row.j,source=row.source,qc0=row.qc0,direct=direct_status,outcome=outcome,
                            direct_until_yr=row.observed_yr,t_c10=row.t_c10,t_e90=row.t_e90,
                            t_HJ=row.t_HJ,psi_first=row.psi_first))
    return join(pd.DataFrame(records))


def run(folder=RESULTS):
    p=build(*(read_table(folder/(k+'.tsv')) for k in ('outcomes','agreement_outcomes','continued_outcomes')))
    assert p.groupby('group').size().to_dict()=={g:96 for g in SETTINGS}
    save(p,folder/'pairs_2myr.tsv')
    return p


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=RESULTS)
    z=run(parser.parse_args().folder)
    baseline=z[z.group=='main']
    print(pd.crosstab(baseline.outcome_0,baseline.outcome_1).to_string())
