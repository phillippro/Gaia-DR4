"""Reuse the prior benchmark/front.py scoring path in full, replacing the input generator only."""
import os,sys,hashlib,json,argparse,multiprocessing as mp
from select_field import D,R,obs,read
from inject import make
import numpy as np,joblib
sys.path.insert(0,str(R/'benchmark'))
import front
os.chdir(R)
import pandas as pd
def draw(d):
    i=str(d['summary']['source_id'])
    y,m=make(index[i],d)
    return dict(Y=y,kind=m['kind'])
def replay(i):
    d=stars[i];pred=front.part(model,d)
    loc=ids[int(i)]
    assert np.array_equal(trial[loc],np.arange(len(loc)))
    assert np.array_equal(hashes[loc],pred['y_hash'])
    assert np.array_equal(kind[loc],pred['kind'])
    return len(loc),max(abs(ml[loc]-pred['ml'])),max(abs(period[loc]-pred['ml_period']))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=6);args=ap.parse_args()
    index={r['source_id']:r for r in read(D/'layout.csv')}
    stars=obs()
    model=joblib.load(R/'mixed/mixed.joblib')
    front.make=draw
    t=pd.read_parquet(D/'field_pairs.parquet',columns=['source_id','ml','ml_period','hash','kind','trial'])
    ids=t.groupby('source_id').indices
    trial=t.trial.to_numpy();kind=t.kind.to_numpy();ml=t.ml.to_numpy();period=t.ml_period.to_numpy()
    hashes=t['hash'].str.encode('ascii').to_numpy()
    with mp.get_context('fork').Pool(args.jobs) as p:
        out=np.array(list(p.imap_unordered(replay,index,chunksize=10)))
    summary=dict(stars=len(index),n=int(out[:,0].sum()),max_abs_score_change=float(out[:,1].max()),max_abs_period_change=float(out[:,2].max()))
    print(summary)
    assert summary['n']==258292 and summary['max_abs_score_change']<1e-12 and summary['max_abs_period_change']<1e-10
    (D/'ml_replay.json').write_text(json.dumps(summary,indent=2))
