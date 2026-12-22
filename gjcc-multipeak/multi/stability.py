"""Post-reveal stress test. Leave one area out and repeat threshold matching.
No training. Do not use these thresholds for selection of real Gaia candidates.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from evaluation5 import Ranking,_key
D=Path(__file__).resolve().parent
K=['source_id','trial']
def run():
    t=pd.read_parquet(D/'external/native.parquet',columns=K+['region','positive','P','oo','oo_period'])
    t=t.merge(pd.read_parquet(D/'predictions.parquet',columns=K+['v5','v4','v5_period','v4_period']),on=K,validate='one_to_one')
    assert len(t)==200000
    hashes=np.array([_key(i,j) for i,j in t[K].itertuples(index=False,name=None)])
    out=[]
    for skip in ['none']+sorted(t.region.unique().tolist()):
        mask=t.region.ne(skip).to_numpy()
        a=t.loc[mask]
        y=a.positive.to_numpy(bool)
        assert y.sum()==len(y)//2
        oo=a.oo.to_numpy(bool)
        k=int((oo&~y).sum())
        ranks={m:Ranking(a[m].to_numpy(),y,hashes[mask]) for m in ('v4','v5')}
        for fp in ([k] if skip!='none' else sorted(set([0,1,3,5,8,10,k,15,20,24,27,30,50,100]))):
            row=dict(omitted=skip,n=int(y.sum()),fp=fp,fpr=fp/y.sum(),native_budget=fp==k)
            for m in ('v4','v5','oo'):
                if m=='oo':
                    if fp!=k:continue
                    v=oo
                else:
                    rank=ranks[m]
                    top,row[m+'_cut'],_,_,_=rank.cut(fp)
                    v=rank.rank<top
                assert int((v&~y).sum())==fp
                keep=v&y
                delta=np.abs(a[m+'_period'].to_numpy()/a.P.to_numpy()-1)
                row[m+'_tp']=int(keep.sum())
                row[m+'_correct']=int((keep&(delta<.05)).sum())
                row[m+'_correct1']=int((keep&(delta<.01)).sum())
            for metric in ['tp','correct','correct1']:
                row['delta_'+metric]=(row['v5_'+metric]-row['v4_'+metric])/y.sum()
            out.append(row)
    r=pd.DataFrame(out)
    ref=r[(r.omitted=='none')&r.native_budget].iloc[0]
    s=pd.read_csv(D/'results/summary.csv')
    for m in ['v4','v5','oo']:
        b=s[(s.protocol=='matched')&(s.group=='all')&(s.method==m)].iloc[0]
        for c in ['tp','correct','correct1']:assert ref[m+'_'+c]==b[c]
    r.to_csv(D/'results/stability.csv',index=False)
    print(r[['omitted','n','fp','delta_tp','delta_correct','delta_correct1']].to_string(index=False))
if __name__=='__main__':run()
