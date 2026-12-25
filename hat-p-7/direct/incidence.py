"""One-sided draw-level limits for rare outcomes by 2 Myr.

These are descriptive marginal limits. They do not test the effect of B.
Classify a draw by the logical OR across its phases. An unanswered phase
keeps a negative draw open, but cannot overturn a positive draw.
"""
from functools import lru_cache
from math import comb, expm1, fsum, log

import pandas as pd
from analyse import read_table, save, RESULTS


@lru_cache(None)
def upper(successes, trials, alpha=.05):
    """Invert the binomial lower tail. An unresolved draw counts as a possible success."""
    if not (0<=successes<=trials and trials>0 and 0<alpha<1):
        raise ValueError('Invalid count or tail probability')
    if successes==trials:
        return 1.
    if successes==0:
        return -expm1(log(alpha)/trials)
    low,high=0.,1.
    for _ in range(64):
        p=(low+high)/2
        cdf=fsum(comb(trials,k)*p**k*(1-p)**(trials-k) for k in range(successes+1))
        if cdf>alpha:
            low=p
        else:
            high=p
    return high


def incidence(frame, endpoint):
    assert frame[endpoint].dropna().isin([0,1]).all()
    assert not frame.duplicated(['id','phase']).any()
    size=frame.groupby('id').size()
    assert size.nunique()==1
    present=frame[endpoint].eq(1).groupby(frame.id).any()
    missing=frame[endpoint].isna().groupby(frame.id).any()
    n=len(size)
    yes=int(present.sum())
    unknown=int((~present & missing).sum())
    return dict(endpoint=endpoint,phases_per_draw=int(size.iloc[0]),draws=n,
                yes=yes,no=n-yes-unknown,unknown=unknown,upper95=upper(yes+unknown,n))


def run(folder=RESULTS):
    rows=[]
    for filename,mode,events in [
            ('outcomes.tsv','direct',['HJ','retro_first','HJ_at','retro_at']),
            ('agreement_outcomes.tsv','combined',['HJ_at','retro_at'])]:
        table=read_table(folder/filename)
        for (group,B),frame in table[table.age==2_000_000].groupby(['group','B']):
            assert len(frame)==96 and frame.id.nunique()==(96 if group=='rep' else 24)
            for key in events:
                rows.append(dict(group=group,age=2_000_000,B=B,mode=mode,**incidence(frame,key)))
    result=pd.DataFrame(rows)
    assert len(result)==60 and not result.duplicated(['group','B','mode','endpoint']).any()
    save(result,folder/'incidence.tsv')
    return result


if __name__=='__main__':
    print(run().to_string(index=False))
