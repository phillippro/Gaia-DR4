"""Independent checks for the withheld GJCC 0.5 trials and the old failure cohort.

No fitting or threshold updates. With --regenerate, reconstruct all AL vectors
and repeat each native numerical failure on an untouched copy of its input.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import sys
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

M=Path(__file__).resolve().parent
R=M.parent
V=R/'hybrid'
E=M/'external'
KEY=['source_id','trial']
N=200_000
METHODS=('oo','v4','v5')
sys.path.insert(0,str(R/'science'))


def load(path):
    return json.loads(path.read_text())


def table(path):
    return pd.read_csv(path,dtype={'source_id':'int64','region':str},float_precision='round_trip')


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def unit_vectors(z):
    a,b=np.deg2rad(z.ra),np.deg2rad(z.dec)
    return np.column_stack((np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)))


def sky():
    plan=load(M/'design.json')
    oldplan=load(V/'design.json')
    a=table(R/'field/selection.csv')
    b=table(V/'external/field/selection.csv')
    c=table(E/'field/selection.csv')
    new=set(plan['external_regions'])
    assert len(new)==5 and set(c.region)==new
    assert plan['external_cell_geometries']==500
    assert set(a.region)==set(plan['train_regions']+plan['cal_regions'])
    assert set(b.region)==set(plan['diagnostic_regions'])==set(oldplan['external_regions'])
    for role in ('train_regions','cal_regions'):
        assert set(plan[role])==set(oldplan[role])
    assert c.source_id.is_unique and c.phot_g_mean_mag.lt(16).all()
    old=set(a.source_id)|set(b.source_id)
    for path in (R/'science/layout.csv',V/'external/layout.csv',R/'epoch/split.csv',R/'newtest/selection.csv'):
        old.update(table(path).source_id)
    assert old.isdisjoint(c.source_id)
    allsky=sum([plan[k+'_regions'] for k in ('train','cal','diagnostic','external')],[])
    assert all(not x.startswith(y) for i,x in enumerate(allsky) for j,y in enumerate(allsky) if i!=j)
    # A Gaia DR4 source_id encodes its NESTED order-12 cell in the high bits.
    for r in new:
        h=int(r[0],16)
        for ch in r[1:]:
            h=4*h+int(ch)
        shift=35+2*(13-len(r))
        assert all(int(s)>>shift==h for s in c.loc[c.region==r,'source_id'])
        assert all(int(s)>>shift!=h for s in old)
    q=unit_vectors(c)
    sep={}
    for k,stars in [('train',a[a.region.isin(plan['train_regions'])]),
                    ('cal',a[a.region.isin(plan['cal_regions'])]),('diagnostic',b)]:
        chord=cKDTree(unit_vectors(stars)).query(q)[0].min()
        sep[k]=float(2*np.degrees(np.arcsin(chord/2)))
        assert sep[k]>0
    layout=table(E/'layout.csv')
    assert layout.source_id.is_unique and set(layout.source_id)<=set(c.source_id)
    assert set(layout.region)==new and layout.G.lt(16).all()
    assert layout.n_geom.gt(0).all() and layout.n_geom.sum()==N//4
    assert layout.region.eq(layout.source_id.map(c.set_index('source_id').region)).all()
    print('Sky check: parents, hosts, minimum parent separation (degrees)',len(c),len(layout),sep)
    return layout


def sorted_records(t,n=N):
    assert len(t)==n and not t.duplicated(KEY).any() and not t[KEY].isna().any().any()
    assert all(pd.api.types.is_integer_dtype(t[k]) for k in KEY)
    return t.sort_values(KEY,ignore_index=True)


def yes(x):
    assert x.isin([0,1]).all()
    return x.to_numpy(bool)


def native(layout):
    receipt=load(E/'native_check.json')
    assert receipt['n']==N and receipt['sources']==len(layout)
    assert receipt['sha']==sha(E/'native.parquet') and receipt['layout_sha']==sha(E/'layout.csv')
    assert str(receipt['solver'])=='1.1.0'
    t=sorted_records(pd.read_parquet(E/'native.parquet'))
    by=layout.set_index('source_id')
    assert set(t.source_id)==set(layout.source_id)
    assert t.source_id.map(by.region).eq(t.region).all() and t.G.lt(16).all()
    assert t.source_id.map(by.g_bin).eq(t.g_bin).all()
    assert t.groupby('source_id').size().eq(4*by.n_geom).all()
    assert t['hash'].nunique()==N and t['hash'].str.fullmatch('[0-9a-f]{64}').all()
    y=yes(t.positive)
    assert y.sum()==N//2 and np.array_equal(t.kind.to_numpy(),y.astype(int))
    assert np.isfinite(t.P[y]).all() and t.P[y].gt(0).all()
    assert t.e[y].between(0,1,inclusive='left').all()
    assert set(t.noise)=={'synthetic','empirical'}
    assert set(t.g_bin)==set(range(4)) and set(t.p_bin)==set(t.m_bin)==set(range(5))
    cells=t.groupby(['kind','noise','g_bin','p_bin','m_bin']).size()
    assert len(cells)==400 and cells.eq(500).all()
    pairs=t.groupby(['source_id','noise','pair'])
    assert len(pairs.size())==N//2 and pairs.size().eq(2).all() and pairs.positive.sum().eq(1).all()
    assert pairs[['p_bin','m_bin']].nunique().eq(1).all().all()
    # Each physical draw appears once under each of the two backgrounds.
    geometry=t[y].groupby(['source_id','P','e','m2_mj'])
    assert len(geometry.size())==N//4 and geometry.size().eq(2).all() and geometry.noise.nunique().eq(2).all()
    selected=yes(t.oo)
    assert np.array_equal(selected,t.reason.eq('passed').to_numpy())
    assert t.loc[selected,['first_pass','triage_pass','rule_A']].eq(1).all().all()
    fail=t.status.eq('failed')
    assert t.status.notna().all() and t.error.notna().all()
    assert fail.eq(t.error.ne('')).all() and not selected[fail.to_numpy()].any()
    print('Native: rows, geometries, cells, failed (kept in denominator)',len(t),len(geometry.size()),len(cells),int(fail.sum()))
    return t


def matched(t,score):
    """Independently reconstruct the accepted set using only the controls and IDs."""
    controls=~yes(t.positive)
    budget=int(yes(t.oo)[controls].sum())
    neg=np.sort(score[controls])[::-1]
    if budget==len(neg):
        return np.ones(len(t),bool)
    cut=neg[budget]
    keep=score>cut
    remaining=budget-int(keep[controls].sum())
    if remaining:
        def tie(i):
            label=f'{t.source_id.iat[i]}/{t.trial.iat[i]}'.encode('ascii')
            return hashlib.blake2b(label,digest_size=16,person=b'blind-eval-v1').digest()
        for i in sorted(np.flatnonzero(score==cut),key=tie):
            if controls[i] and remaining==0:
                break
            keep[i]=True
            remaining-=int(controls[i])
    assert int(keep[controls].sum())==budget
    return keep


def bench(t):
    pred=sorted_records(pd.read_parquet(M/'predictions.parquet',columns=KEY+[
        'v4','v4_period','v4_deploy','v5','v5_period','v5_deploy']))
    dec=sorted_records(pd.read_parquet(M/'results/decisions.parquet'))
    for col in KEY:
        np.testing.assert_array_equal(pred[col],t[col])
    for col in KEY+['positive','noise','region','pair']:
        np.testing.assert_array_equal(dec[col],t[col])
    s=table(M/'results/summary.csv').set_index(['protocol','method','group'],verify_integrity=True)
    cuts={'v4':float(load(V/'lock.json')['cuts']['hy']),'v5':float(load(M/'lock.json')['cut'])}
    y=yes(t.positive)
    assert int(y.sum())==int((~y).sum())==100_000
    oo=yes(t.oo)
    known=int(oo[~y].sum())
    backgrounds={n:np.flatnonzero(t.noise.eq(n)) for n in ('synthetic','empirical')}
    for method in METHODS:
        if method=='oo':
            masks=dict(matched=oo,deploy=oo,within=oo)
            period=t.oo_period.to_numpy(float)
        else:
            score=pred[method].to_numpy(float)
            assert np.isfinite(score).all() and np.isfinite(cuts[method])
            fixed=score>cuts[method]
            np.testing.assert_array_equal(fixed,yes(pred[method+'_deploy']))
            within=np.zeros(len(t),bool)
            for ii in backgrounds.values():
                within[ii]=matched(t.iloc[ii],score[ii])
            masks=dict(matched=matched(t,score),deploy=fixed,within=within)
            period=pred[method+'_period'].to_numpy(float)
        err=np.full(len(t),np.inf)
        valid=y&np.isfinite(period)&(period>0)
        err[valid]=np.abs(period[valid]/t.P.to_numpy()[valid]-1.)
        for protocol,keep in masks.items():
            col=protocol+'_'+method
            np.testing.assert_array_equal(keep,yes(dec[col]))
            correct=keep&(err<.05)
            correct1=keep&(err<.01)
            if protocol!='within':
                np.testing.assert_array_equal(correct,yes(dec[col+'_correct']))
                np.testing.assert_array_equal(correct1,yes(dec[col+'_correct1']))
            if protocol=='matched':
                assert keep[~y].sum()==known
            groups={'noise_'+k:ii for k,ii in backgrounds.items()}
            if protocol!='within':
                groups['all']=np.arange(len(t))
            for group,ii in groups.items():
                row=s.loc[(protocol,method,group)]
                pos=y[ii]
                nn=int((~pos).sum())
                np_=int(pos.sum())
                tp=int(keep[ii][pos].sum())
                fp=int(keep[ii][~pos].sum())
                ok=int(correct[ii].sum())
                ok1=int(correct1[ii].sum())
                if protocol=='within':
                    assert fp==oo[ii][~pos].sum()
                assert (row.n_pos,row.n_neg,row.fp,row.tp,row.correct,row.correct1)==(np_,nn,fp,tp,ok,ok1)
                np.testing.assert_allclose([row.fpr,row.detection,row.recovery,row.recovery1,row.purity_P],
                    [fp/nn,tp/np_,ok/np_,ok1/np_,ok/tp if tp else np.nan],rtol=0,atol=1e-14,equal_nan=True)
                if group=='all':
                    print(protocol,method,'FP, TP, correct 5%, correct 1%',fp,tp,ok,ok1)


def verify_y(t):
    from select_field import read,obs
    from inject import make,digest,SEED
    assert SEED==load(E/'native_check.json')['seed']
    by=t.groupby('source_id').indices
    data=obs(E/'field')
    arrays={c:t[c].to_numpy() for c in ['P','e','m2_mj','positive','trial','pair','noise','kind','p_bin','m_bin']}
    hashes=t['hash'].to_numpy()
    failed=t.status.eq('failed').to_numpy()
    n,retried=0,0
    for row in read(E/'layout.csv'):
        sid=row['source_id']
        ii=by[int(sid)]
        size=4*int(row['n_geom'])
        assert size==len(ii)
        Y,meta=make(row,data[sid])
        for key,arr in arrays.items():
            if key=='noise':
                np.testing.assert_array_equal(arr[ii],meta[key][:size])
            else:
                np.testing.assert_allclose(arr[ii],meta[key][:size],rtol=1e-13,atol=1e-14,equal_nan=True)
        assert [digest(u) for u in Y[:size]]==hashes[ii].tolist(),sid
        for j in np.flatnonzero(failed[ii]):
            from run_field import OO
            response=OO.solve(data[sid],Y[j].copy())
            saved=t.iloc[ii[j]]
            assert (response['status'],response['error'],response['in_catalog'])==(saved.status,saved.error,0)
            retried+=1
        n+=size
    assert n==N and retried==failed.sum()
    print('AL hashes regenerated, numerical failures reproduced',n,retried)


def retrospective():
    from historical import cases
    a=sorted_records(cases(),4590)
    z=sorted_records(table(M/'retrospective.csv'),4590)
    for key in KEY:
        np.testing.assert_array_equal(z[key],a[key])
    np.testing.assert_allclose(z.P,a.P,rtol=1e-12,atol=0)
    np.testing.assert_allclose(z.v4_period,a.hy_period,rtol=1e-12,atol=0)
    assert not (np.abs(z.v4_period/z.P-1)<.05).any()
    ok=(np.abs(z.v5_period/z.P-1)<.05).to_numpy()
    any_ok=yes(z.any_correct)
    assert np.all(~ok|any_ok)
    # When the refined-period matrix is packaged, check its oracle count too.
    path=M/'historic_orbit.npz'
    if path.exists():
        idx=sorted_records(pd.read_parquet(V/'predictions.parquet',columns=KEY),100_000)
        with np.load(path,allow_pickle=False) as f:
            ix=f['idx']
            periods=f['period']
        assert len(ix)==len(periods) and len(np.unique(ix))==len(ix)
        ids=idx.iloc[ix].reset_index(drop=True).reset_index(names='row')
        sel=z[KEY].merge(ids,on=KEY,how='left',validate='one_to_one')
        assert sel.row.notna().all()
        p=periods[sel.row.to_numpy(int)]
        np.testing.assert_array_equal(any_ok,(np.abs(p/z.P.to_numpy()[:,None]-1)<.05).any(axis=1))
        print('Historical candidate coverage rechecked from refined periods')
    print('Historical cohort, any candidate, selected peak, matched recovery, frozen recovery',
          len(z),int(any_ok.sum()),int(ok.sum()),int((ok&yes(z.v5_matched)).sum()),int((ok&yes(z.v5_deploy)).sum()))


def main():
    if not __debug__:
        raise RuntimeError('Run Python without -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--regenerate',action='store_true',help='rebuild all 200,000 AL vectors and rerun native failures')
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--sky-only',action='store_true',help='check the selected sky regions and layout')
    group.add_argument('--historical-only',action='store_true',help='check only the 4,590 old failures')
    group.add_argument('--external-only',action='store_true',help='skip the old failure cohort')
    args=parser.parse_args()
    if args.regenerate and (args.sky_only or args.historical_only):
        parser.error('--regenerate requires the external trials')
    if not args.historical_only:
        layout=sky()
        if not args.sky_only:
            t=native(layout)
            bench(t)
            if args.regenerate:
                verify_y(t)
    if not (args.external_only or args.sky_only):
        retrospective()
    print('All requested checks passed')


if __name__=='__main__':
    main()
