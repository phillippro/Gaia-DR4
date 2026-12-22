"""Repeat the 200k-row evaluation and the 4,590-case accounting offline."""
import os,sys
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import tempfile
from pathlib import Path
import pandas as pd
import numpy as np
from multi.evaluation5 import evaluate
D=Path(__file__).resolve().parent
def main():
    parts=sorted((D/'evaluation').glob('*.parquet'))
    assert len(parts)==5
    a=pd.concat([pd.read_parquet(p) for p in parts],ignore_index=True)
    assert len(a)==200000 and a.positive.sum()==100000 and a.source_id.nunique()==3478
    assert set(a.region)=={p.stem for p in parts}
    with tempfile.TemporaryDirectory() as td:
        out=evaluate(a,td)
        for name in ('summary','intervals'):
            c=pd.read_csv(D/'multi/results'/(name+'.csv'))
            b=pd.read_csv(Path(td)/(name+'.csv'))
            pd.testing.assert_frame_equal(b,c,rtol=1e-12,atol=1e-12)
        s=out['summary']
        print(s[s.group.eq('all')][['protocol','method','fp','tp','correct','correct1','detection','recovery']].to_string(index=False))
    k=['source_id','trial','hash']
    old=pd.read_csv(D/'multi/cases4590.csv',dtype={'source_id':str})
    t=pd.read_csv(D/'multi/retrospective.csv.gz',dtype={'source_id':str,'region':str},float_precision='round_trip')
    assert len(t)==4590 and len(t.merge(old,on=k,validate='1:1'))==4590
    cols=[p for p in t.columns if p.startswith('p_') and p!='p_bin']
    assert cols[:3]==['p_old_raw','p_old_clean','p_openorbit'] and len(cols)==15
    ok=np.abs(t[cols].to_numpy()/t.P.to_numpy()[:,None]-1)<.05
    assert not ok[:,:3].any()
    assert ok.any(1).sum()==1617 and (ok.any(1)==t.any_correct).all()
    for eps,n in [(.05,259),(.01,53)]:
        hit=np.abs(t.v5_period/t.P-1)<eps
        assert (hit&t.v5_matched).sum()==n
    assert t.top3.sum()==1052 and t.top5.sum()==1481
    print('Verified paired results, both 2,000-draw intervals and 4,590 historic failures.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Disable Python -O before running.')
    main()
