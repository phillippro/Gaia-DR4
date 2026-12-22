"""Independent checks of separation, scores, orbit labels, denominator, and equal false-positive counts."""
from blind import H,E,R,pd,np,json,KEYS,plan,checklock,infer,filehash
from pathlib import Path
from scipy.spatial import cKDTree
from inject import make,digest
from select_field import obs,read
import argparse

def unit_vectors(z):
    a,b=np.deg2rad(z.ra),np.deg2rad(z.dec)
    return np.column_stack((np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)))
def sky():
    old=pd.read_csv(R/'field/selection.csv',dtype={'region':str,'source_id':'int64'})
    new=pd.read_csv(E/'field/selection.csv',dtype={'region':str,'source_id':'int64'})
    assert len(new)==3024 and set(new.region)==set(plan['external_regions'])
    assert not set(old.source_id)&set(new.source_id)
    assert new.phot_g_mean_mag.lt(16).all()
    allsky=sum([plan[role+'_regions'] for role in ('train','cal','external')],[])
    assert all(not a.startswith(b) for i,a in enumerate(allsky) for j,b in enumerate(allsky) if i!=j)
    q=unit_vectors(new)
    sep={}
    for k in ['train','cal']:
        row=old[old.region.isin(plan[k+'_regions'])]
        dist=cKDTree(unit_vectors(row)).query(q)[0].min()
        sep[k]=float(2*np.degrees(np.arcsin(dist/2)))
    x=pd.read_csv(R/'science/layout.csv',dtype={'region':str})
    z=pd.read_csv(E/'layout.csv',dtype={'region':str})
    assert int(z.n_geom.sum())==25000 and len(z)==z.source_id.nunique()==2860
    assert z.G.lt(16).all() and not set(x.source_id)&set(z.source_id)
    assert x.source_id.is_unique
    # Gaia NESTED source_id ranges of the entire new regions.
    extra=set(pd.read_csv(R/'epoch/split.csv').source_id)|set(pd.read_csv(R/'newtest/selection.csv').source_id)
    for r in plan['external_regions']:
        h=int(r[0],16)
        for c in r[1:]:h=4*h+int(c)
        shift=35+2*(12-len(r)+1)
        assert all((int(s)>>shift)==h for s in z.source_id[z.region==r])
        assert all((int(s)>>shift)!=h for s in extra)
    print('Separation audit (degrees between sampled parent stars)',sep)
    return sep
def bench():
    lock=checklock()
    mine=pd.read_parquet(H/'training_negatives.parquet')
    assert set(mine.region)==set(plan['train_regions']) and mine.hard.sum()==lock['hard_negatives']
    assert not mine.duplicated(KEYS).any() and mine.groupby('region').mine_fold.nunique().eq(1).all()
    assert (mine.hard==(mine.oof_hard|mine.ml4_hard)).all()
    assert len(mine)==lock['training_neg']
    cal=pd.read_parquet(H/'calibration.parquet')
    assert set(cal.region)==set(plan['cal_regions']) and not set(cal.source_id)&set(mine.source_id)
    for k,c in lock['cuts'].items():
        assert ((~cal.positive)&(cal[k]>c)).sum()==lock['cal_fp']==cal.oo[~cal.positive].sum()
    assert set(lock['features']).isdisjoint(['trial','source_id','kind','positive','P','e','noise','region','pair','oo','first_pass','rule_A','scan_z','snr','m_bin','g_bin','p_bin'])
    for k in ['development','external']:
        rec=json.loads((H/(k+'_features.json')).read_text())
        assert filehash(H/(k+'_features.parquet'))==rec['stage_sha']
        assert rec['original_sha']==filehash(R/'science/field_pairs.parquet' if k=='development' else E/'native.parquet')
    x=pd.read_parquet(H/'external_features.parquet')
    assert len(x)==100000 and set(x)==set(lock['features']+KEYS)
    pred=pd.read_parquet(H/'predictions.parquet')
    assert (x[KEYS]==pred[KEYS]).all().all()
    re=infer(x,lock)
    for c in re:
        np.testing.assert_allclose(re[c].to_numpy(),pred[c].to_numpy(),rtol=1e-12,atol=1e-12)
    t=pd.read_parquet(E/'native.parquet').sort_values(KEYS,ignore_index=True)
    dec=pd.read_parquet(H/'results/decisions.parquet').sort_values(KEYS,ignore_index=True)
    for c in KEYS+['positive','noise','region','pair']:assert (t[c]==dec[c]).all()
    assert set(t.region)==set(plan['external_regions'])
    assert t['hash'].nunique()==len(t)==100000
    assert t.source_id.nunique()==2860 and (t[KEYS]==x[KEYS]).all().all()
    assert t.groupby(['source_id','pair']).positive.sum().eq(1).all()
    assert t.groupby(['kind','noise','g_bin','m_bin','p_bin']).size().eq(250).all()
    assert not set(t.source_id)&(set(mine.source_id)|set(cal.source_id))
    assert t.oo.eq(1).equals(t.reason.eq('passed'))
    np.testing.assert_allclose(t.ml,pred.ml,atol=1e-12,rtol=0)
    np.testing.assert_allclose(t.ml_period,pred.ml_period,atol=1e-12,rtol=0)
    y=t.positive
    assert int(y.sum())==50000
    fp=int(t.oo[~y].sum())
    src=pd.read_csv(H/'results/summary.csv',float_precision='round_trip')
    for protocol in ('matched','deploy'):
        for m in ('hy','ml','oo'):
            got=dec[protocol+'_'+m].astype(bool)
            if m=='oo':assert (got==t.oo.astype(bool)).all()
            elif protocol=='matched':
                assert got[~y].sum()==fp
                assert pred[m][got].min()>=pred[m][~got].max() or not got.any()
            else:assert (got==(pred[m]>lock['cuts'][m])).all()
            period=(t if m=='oo' else pred)[m+'_period']
            err=(period/t.P-1).abs()
            correct=y&got&(err<.05)
            assert correct.equals(dec[protocol+'_'+m+'_correct'])
            r=src[(src.protocol==protocol)&(src.method==m)&(src.group=='all')].iloc[0]
            assert got[~y].sum()==r.fp and got[y].sum()==r.tp and r.correct==correct.sum()
            assert (got&y&(err<.01)).sum()==r.correct1
            print(protocol,m,'fp',r.fp,'tp',r.tp,'correct',r.correct)
    real=pd.read_csv(H/'observed.csv')
    assert len(real)==real.source_id.nunique()==2869
    assert set(t.source_id)<=set(real.source_id)
    assert len(pd.read_csv(H/'observed_skipped.csv'))==155
    return t
def verify_y(t):
    by=t.groupby('source_id').indices
    d=obs(E/'field');n=0
    for r in read(E/'layout.csv'):
        sid=r['source_id'];idx=by[int(sid)];Y,m=make(r,d[sid])
        assert len(idx)==4*int(r['n_geom'])
        for c in ['P','positive','trial','pair','noise','kind','m2_mj','p_bin','m_bin','e']:
            v=t[c].to_numpy()[idx]
            if c=='noise':assert np.array_equal(v,m[c][:len(idx)])
            else:np.testing.assert_allclose(v,m[c][:len(idx)],equal_nan=True)
        assert [digest(y) for y in Y[:len(idx)]]==t['hash'].to_numpy()[idx].tolist()
        n+=len(idx)
    print('regenerated AL hashes',n)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Please run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('--regenerate',action='store_true')
    p.add_argument('--sky-only',action='store_true')
    opt=p.parse_args()
    sky()
    if not opt.sky_only:
        t=bench()
        if opt.regenerate:verify_y(t)
    print('All requested checks passed')
