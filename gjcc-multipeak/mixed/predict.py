"""Apply the four-class screen to external series (one source at a time)."""
from mixed import *
def infer(dataset):
    m=joblib.load(D/'mixed.joblib')
    cut=json.load(open(D/'cuts.json'))['ML4']
    results=[]
    for sid,d in dataset.items():
        try:
            a=array(d)
            X=R.feats(a,a[:,4:5]);v=m.predict_proba(X)[0];s=v[2:].sum()
            raw=X[0,16];clear=X[0,17];p=clear if v[3]>v[2] else raw
            results.append(dict(source_id=sid,n=len(a),noise=v[0],scan=v[1],orbit=v[2],mixed=v[3],
                orbit_score=s,pass_screen=int(s>=cut),raw_P=raw,conditional_P=clear,adopt_P=p,
                at_boundary=int(p<10.01 or p>3999.99),error=''))
        except (KeyError,ValueError,TypeError,np.linalg.LinAlgError,AssertionError) as exc:
            results.append(dict(source_id=sid,error=repr(exc)))
    return results
if __name__=='__main__':
    # run.py uses its own directory while importing. Resolve user paths relative to the calling directory.
    import argparse
    pa=argparse.ArgumentParser()
    pa.add_argument('file',type=Path);pa.add_argument('result',type=Path)
    z=pa.parse_args()
    out=CALLDIR/z.result
    if out.exists():raise FileExistsError(out)
    rows=infer(json.load((CALLDIR/z.file).open()))
    with out.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for x in rows for k in x)))
        w.writeheader();w.writerows(rows)
    print('Processed:',len(rows),'failed:',sum(bool(x['error']) for x in rows))
