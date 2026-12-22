"""Lightweight offline audit. All rows, dense ranks, exact period-hit bits and frozen flags.

python -B v06/compact.py --write   # needs full archive after scoring
python -B v06/compact.py           # compact public release, no models or network
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np
import pandas as pd
import argparse,hashlib,json
from eval6 import _key,METHODS,REQUIRED,E_BOUNDS
D=Path(__file__).resolve().parent
F=D/'counts'
def write():
    from measure import loadtable
    F.mkdir(exist_ok=True)
    a=loadtable([k for k in REQUIRED if k not in ('source_id','trial') and k[:2] not in ('v5','v6')],
                [k for k in REQUIRED if k[:2] in ('v5','v6')]+['grade'])
    c=a[['source_id','trial','region','g_bin','p_bin','m_bin','noise','positive','oo','v5_deploy','v6_deploy','grade']].copy()
    e=a.groupby(['source_id','pair','noise'],sort=False).e.transform('max')
    assert e.notna().all()
    c['e_bin']=np.searchsorted(E_BOUNDS,e,side='right')
    for k in ('g_bin','p_bin','m_bin','e_bin'):c[k]=c[k].astype('int8')
    for m in METHODS:
        if m!='oo':
            z=a[m].to_numpy()
            assert np.isfinite(z).all()
            c[m+'_rank']=np.unique(z,return_inverse=True)[1].astype('int32')
        err=(a[m+'_period']/a.P-1).abs()
        c[m+'_hit']=(err<.05).astype('int8')+(err<.01).astype('int8')
    for region,u in c.groupby('region'):
        u.drop(columns='region').to_parquet(F/(region+'.parquet'),index=False,compression='zstd',compression_level=12)
    meta=dict(source=[json.loads((D/'committed.json').read_text())['sha'],json.loads((D/'external/native_check.json').read_text())['native_sha256']],
              files={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in F.glob('*.parquet')})
    (F/'manifest.json').write_text(json.dumps(meta,indent=2,sort_keys=True))
def choose(a,y):
    """Independent matched-FP implementation. Use a deterministic row tie break only at a split tie."""
    take={'oo':a.oo.to_numpy(bool)}
    k=int((take['oo']&~y).sum())
    for m in ['v5','v6']:
        z=a[m+'_rank'].to_numpy()
        if k==int((~y).sum()):v=np.ones(len(a),bool)
        else:
            b=np.partition(-z[~y],k)[k];v=z> -b
            extra=k-int((v&~y).sum())
            if extra:
                t=np.flatnonzero(z== -b)
                t=sorted(t,key=lambda j:_key(a.source_id.iat[j],a.trial.iat[j]))
                for j in t:
                    if not y[j]:
                        if extra==0:break
                        extra-=1
                    v[j]=True
        assert int((v&~y).sum())==k
        take[m]=v
    return take
def groups(a):
    yield 'all',np.arange(len(a))
    for col in ('region','noise','g_bin','p_bin','m_bin','e_bin'):
        for g,i in a.groupby(col).indices.items():yield col+'_'+str(g),i
    for cols,key in [(['p_bin','m_bin'],'pm'),(['g_bin','p_bin','m_bin'],'gpm')]:
        for g,i in a.groupby(cols).indices.items():yield key+'_'+'_'.join(map(str,g)),i
def check():
    parts=[]
    meta=json.loads((F/'manifest.json').read_text())
    assert len(meta['files'])==12
    for name,h in meta['files'].items():
        f=F/name
        assert hashlib.sha256(f.read_bytes()).hexdigest()==h
        parts.append(pd.read_parquet(f).assign(region=f.stem))
    a=pd.concat(parts,ignore_index=True);del parts
    assert len(a)==2000000 and a.source_id.nunique()==6221 and not a.duplicated(['source_id','trial']).any()
    assert a.groupby('source_id').region.nunique().eq(1).all()
    y=a.positive.to_numpy(bool)
    assert y.sum()==1000000 and a.groupby(['g_bin','m_bin','p_bin','positive','noise']).size().eq(5000).all()
    full=choose(a,y)
    deploy=dict(oo=full['oo'],v5=a.v5_deploy.to_numpy(bool),v6=a.v6_deploy.to_numpy(bool))
    assert np.array_equal(a.grade.ne('N').to_numpy(),deploy['v6'])
    within={m:np.zeros(len(y),bool) for m in METHODS}
    for _,i in a.groupby('noise').indices.items():
        for m,sel in choose(a.iloc[i],y[i]).items():within[m][i]=sel
    table=pd.read_csv(D/'results/summary.csv').set_index(['protocol','method','group'])
    seen=set()
    for tag,choices in [('matched',full),('deploy',deploy),('within',within)]:
        for label,ix in groups(a):
            if tag=='within' and not label.startswith('noise_'):continue
            hosts=len(np.unique(a.source_id.to_numpy()[ix]))
            for m,yes in choices.items():
                key=(tag,m,label);q=table.loc[key];seen.add(key)
                pos=y[ix];s=yes[ix]
                hit=a[m+'_hit'].to_numpy()[ix]
                assert not (hit[~pos]>0).any()
                row=dict(hosts=hosts,n_pos=pos.sum(),n_neg=(~pos).sum(),tp=(s&pos).sum(),fp=(s&~pos).sum(),
                    correct=(s&(hit>=1)).sum(),correct1=(s&(hit==2)).sum(),unfiltered_match=(hit>=1).sum())
                for k,v in row.items():assert q[k]==v,(key,k,v,q[k])
                for k,col,den in [('fpr','fp','n_neg'),('detection','tp','n_pos'),('recovery','correct','n_pos'),('recovery1','correct1','n_pos')]:
                    assert abs(q[k]-row[col]/row[den])<1.e-12
                if label=='all':print(tag,m,'FP',row['fp'],'TP',row['tp'],'correct at 5%, 1%',row['correct'],row['correct1'])
    assert len(seen)==len(table)
    for r in pd.read_csv(D/'results/grades.csv').query('score=="reliability"').itertuples():
        w=deploy['v6'] if r.grade=='all' else a.grade.eq(r.grade).to_numpy()
        assert r.n==w.sum() and r.correct==(a.v6_hit.to_numpy()[w]>0).sum() and r.fp==int((~y&w).sum())
    print('Compact audit passed:',len(a),'rows,',len(seen),'summary cells and 0.6 grades')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    if ap.parse_args().write:write()
    check()
