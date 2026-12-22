"""Exploratory, post-benchmark routing: retain 0.5 admissions and compare the 0.6 period.
Only the supplemental isotonic mapping is new. No change to the three benchmark methods.
"""
import argparse, json, hashlib,os
from pathlib import Path
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[key]='1'
import numpy as np
import pandas as pd
D=Path(__file__).resolve().parent
path=D/'review_curve.json'
def freeze():
    from sklearn.isotonic import IsotonicRegression
    file=D/'calibration.parquet'
    digest=hashlib.sha256(file.read_bytes()).hexdigest()
    assert digest==json.loads((D/'lock.json').read_text())['sha256']['calibration.parquet']
    a=pd.read_parquet(file)
    assert a.region.nunique()==4 and len(a)==64276
    b=a[a.v5_deploy]
    ok=b.positive&((b.v6_period/b.P-1).abs()<.05)
    iso=IsotonicRegression(y_min=0,y_max=1,out_of_bounds='clip').fit(b.v6_raw,ok.astype(float))
    path.write_text(json.dumps(dict(calibration_sha256=digest,n=len(b),correct=int(ok.sum()),
        x=iso.X_thresholds_.tolist(),y=iso.y_thresholds_.tolist()),indent=1))
def review(t):
    curve=json.loads(path.read_text())
    u=t.v5_deploy.to_numpy(bool)
    s=np.interp(t.v6_raw.to_numpy(),curve['x'],curve['y'])
    return pd.DataFrame(dict(review_select=u,review_period=t.v6_period.where(u),
          review_rel=np.where(u,s,np.nan),review_grade=np.select([~u,s>=.95,s>=.70],['N','A','B'],default='C'),
          review_disagree=u&((t.v6_period/t.v5_period-1).abs()>=.05)))
def evaluate():
    from measure import loadtable,OUT
    t=loadtable(['positive','P'],['v6_period','v5_period','v6_raw','v5_deploy'])
    d=pd.read_parquet(OUT/'decisions.parquet',columns=['source_id','trial','matched_v5'])
    assert d.source_id.equals(t.source_id) and (d.trial==t.trial).all()
    s=review(t)
    rows=[]
    for k,w in [('matched',d.matched_v5),('deploy',s.review_select)]+[(k,s.review_grade.eq(k)) for k in 'ABC']:
        r=t[w]
        hit=r.positive&((r.v6_period/r.P-1).abs()<.05)
        h1=r.positive&((r.v6_period/r.P-1).abs()<.01)
        rows.append(dict(sample=k,n=len(r),fp=int((~r.positive).sum()),tp=int(r.positive.sum()),correct=int(hit.sum()),correct1=int(h1.sum()),
            purity=hit.mean(),brier=((hit.astype(float)-s.loc[w,'review_rel'])**2).mean() if k!='matched' else None))
    out=pd.DataFrame(rows)
    print(out.to_string(index=False))
    out.to_csv(OUT/'review.csv',index=False)
    for e,m in [(.05,'correct'),(.01,'correct1')]:
        v=pd.read_csv(OUT/'attribution.csv')
        assert out.iloc[0][m]==v[v.tolerance.eq(e)&v.subset.eq('all')].old_new.iat[0]
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true',help='Build the optional reliability curve on the four old calibration fields')
    p.add_argument('--check',action='store_true')
    p.add_argument('--input',type=Path);p.add_argument('--out',type=Path)
    args=p.parse_args()
    if args.freeze:freeze()
    if args.check:evaluate()
    if args.input:
        if not args.out or args.out.resolve()==args.input.resolve():p.error('Provide a distinct output file')
        t=pd.read_csv(args.input,dtype={'source_id':str,'region':str},float_precision='round_trip')
        args.out.parent.mkdir(parents=True,exist_ok=True)
        pd.concat([t,review(t)],axis=1).to_csv(args.out,index=False)
