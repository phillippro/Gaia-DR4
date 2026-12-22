"""Apply the locked models to unknown hosts. All numeric scores precede the truth join."""
from model import R,H,KEYS,SCORE,data,columns,predict,pd,np,joblib,plan,filehash
from features import E
from evaluation import evaluate
import sys,json,argparse

def checklock():
    info=json.loads((H/'lock.json').read_text())
    for k,v in info['sha256'].items():
        assert filehash(H/k)==v,'Freeze mismatch: '+k
    return info
def infer(x,lock):
    models=joblib.load(H/'frozen.joblib')
    y=predict(x[lock['features']],models)
    for name,cut in lock['cuts'].items():y[name+'_deploy']=y[name].gt(cut)
    return y
def predict_external():
    lock=checklock()
    meta=json.loads((H/'external_features.json').read_text())
    assert meta['stage_sha']==filehash(H/'external_features.parquet')
    x=pd.read_parquet(H/'external_features.parquet')
    assert set(x.columns)==set(KEYS+lock['features']) and len(x)==100000
    prediction=infer(x,lock)
    r=pd.concat([x[KEYS],prediction],axis=1)
    assert len(r)==100000 and not r.duplicated(KEYS).any()
    dst=H/'predictions.parquet'
    r.to_parquet(dst,index=False,compression='zstd')
    (H/'predicted.json').write_text(json.dumps(dict(predicted=len(r),predictions=filehash(dst),lock=filehash(H/'lock.json'),
        feature_hash=meta['stage_sha']),indent=2))
    print('Predictions written without truth labels')
def reveal():
    lock=checklock()
    receipt=json.loads((H/'predicted.json').read_text())
    assert receipt['predictions']==filehash(H/'predictions.parquet')
    assert receipt['lock']==filehash(H/'lock.json')
    assert receipt['feature_hash']==filehash(H/'external_features.parquet')
    original=E/'native.parquet'
    assert filehash(original)==json.loads((H/'external_features.json').read_text())['original_sha']
    v=pd.read_parquet(H/'predictions.parquet')
    t=pd.read_parquet(original)
    assert t.source_id.dtype=='int64' and t.positive.sum()==50000
    assert len(t)==100000 and t['hash'].nunique()==100000 and t.G.lt(16).all()
    assert set(t.region)==set(plan['external_regions'])
    assert t.groupby(['kind','noise','g_bin','p_bin','m_bin']).size().eq(250).all()
    assert (t.oo.eq(1)==t.reason.eq('passed')).all()
    assert (t.error.ne('')==t.status.eq('failed')).all() and not t.oo[t.status=='failed'].any()
    assert t.loc[t.oo.eq(1),['first_pass','triage_pass','rule_A']].eq(1).all().all()
    for f in ['field/selection.csv','epoch/split.csv','newtest/selection.csv']:
        assert not set(t.source_id)&set(pd.read_csv(R/f,usecols=['source_id']).source_id)
    assert not set(t['hash'])&set(pd.read_parquet(R/'science/field_pairs.parquet',columns=['hash'])['hash'])
    z=t.merge(v,on=KEYS,validate='1:1',suffixes=('','_scored'))
    assert len(z)==100000 and np.allclose(z.ml,z.ml_scored,rtol=0,atol=1e-12)
    assert (z.ml_period==z.ml_period_scored).all()
    z=z.drop(columns=['ml_scored','ml_period_scored'])
    results=evaluate(z,H/'results')
    s=results['summary']
    print(s[s.group=='all'][['protocol','method','n_neg','fp','tp','correct','correct1','fpr','detection','recovery','purity_P']].to_string(index=False))
    print('native fit exceptions',len(z[z.error.ne('')]))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['predict','reveal','both'],default='both',nargs='?')
    args=ap.parse_args()
    if args.mode in ('predict','both'):predict_external()
    if args.mode in ('reveal','both'):reveal()
