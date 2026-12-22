"""Regenerate arrays from real templates and the released seed, check vector hashes and audit selections."""
import os,sys,json,hashlib,collections,math
from pathlib import Path
import argparse
from select_field import R,D,obs,read
from inject import make,digest
import numpy as np
def main(preflight=False):
    layout=read(D/'layout.csv');data=obs()
    assert len(layout)==6367 and len(data)==6691
    if not preflight:
        import pandas as pd
        t=pd.read_parquet(D/'field_pairs.parquet')
        assert (t.error.ne('')==t.status.eq('failed')).all() and t.loc[t.status.eq('failed'),'oo'].eq(0).all() and t.oo.isin([0,1]).all()
        assert (t.ml.between(0,1+1e-14)&t.ml_period.notna()).all()
        groups=t.groupby('source_id').indices
        assert len(groups)==len(layout)
        assert not t.duplicated(['source_id','trial']).any()
        # Mandatory original acceptance tests, evaluated after the fit.
        accept=t[t.oo==1]
        assert ((accept.triage_pass==1)&(accept.first_pass==1)&(accept.rule_A==1)&(accept.a0_over_error>5)&(accept.parallax_over_error>5)&(accept.reduced_chi2_orbit<2)).all()
        assert ((t.oo==1)==t.reason.eq('passed')).all()
        assert (t.groupby('kind').size().loc[[0,1]].to_numpy()==100000).all()
        assert not t.source_id.isin(pd.read_csv(R/'epoch/split.csv').source_id).any()
    n=0;counts=collections.Counter();vs=[];worst=0;hashes=set();geoms=set()
    for r in layout:
        sid=r['source_id'];Y,z=make(r,data[sid]);h=[digest(y) for y in Y];hashes.update(h)
        n+=len(Y);counts.update(z['kind'].tolist());vs.append(z['visits'])
        assert np.isfinite(Y).all() and (z['a0']>=0).all()
        neg=z['kind']==0;dark=z['kind']==1
        assert np.all(np.abs(Y[dark]-Y[neg]).max(axis=1)>0)
        assert z['n_obs']>=30 and z['G']<16 and np.min(z['a0'][dark])>0
        if preflight:continue
        d=t.iloc[groups[int(sid)]].sort_values('trial')
        assert d['hash'].tolist()==h
        for k in ['P','trial','m2_mj','G','a0','kind','m1_msun','e','pair','cell','p_bin','m_bin','g_bin','n_obs','snr','distance_pc']:
            np.testing.assert_allclose(d[k].to_numpy(),z[k],rtol=1e-12,equal_nan=True)
    result=dict(n_hosts=len(layout),n_vectors=n,n_unique_vectors=len(hashes),visit_min=min(vs),n_with_under12_visits=sum(v<12 for v in vs),kind_counts={str(k):int(v) for k,v in counts.items()},checked_fits=not preflight)
    print(result)
    (D/('preflight.json' if preflight else 'field_check.json')).write_text(json.dumps(result,indent=2))
if __name__=='__main__':main('--preflight' in sys.argv)
