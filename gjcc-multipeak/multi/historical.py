"""Reconstruct the originally missed subset, without using it to train or tune."""
from pathlib import Path
import sys
M=Path(__file__).resolve().parent
V=M.parent/'hybrid'
sys.path.insert(0,str(V))
from peak_audit import load_inputs,PEAKS
import numpy as np,pandas as pd
keys=['source_id','trial']
def cases():
    t=load_inputs()
    p=t.P.to_numpy()
    bad=~(np.abs(t[PEAKS].to_numpy()/p[:,None]-1)<.05).any(1)
    u=t[t.positive&t.matched_hy&bad].copy()
    assert len(u)==4590 and not u.duplicated(keys).any()
    old=pd.read_parquet(V/'external/native.parquet',columns=keys+'region p_bin m_bin noise e snr G hash'.split())
    z=u.merge(old,on=keys,validate='one_to_one').sort_values(keys,ignore_index=True)
    assert len(z)==4590
    return z
if __name__=='__main__':
    z=cases()
    z[keys+['hash']].to_csv(M/'cases4590.csv',index=False)
    print(z.groupby('p_bin').agg({'P':['size','median'],'hy_period':'median','e':'median','snr':'median'}))
    print(z.noise.value_counts(),z.source_id.nunique())
    print(pd.crosstab(z.p_bin,pd.cut(z.e,[0,.3,.6,.8,1])))
