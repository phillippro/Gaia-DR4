"""Descriptive reranking of frozen candidates, holding decisions and all candidate scores fixed."""
from bench import paths,partition,KEYS,Pcols,Scols,np,pd,argparse
def choices(which):
    folder,out=paths(which)
    n=pd.read_parquet(partition(which)[2],columns=KEYS+['positive','P']).sort_values(KEYS,ignore_index=True)
    cand=pd.read_parquet(folder/'candidates.parquet')
    dec=pd.read_parquet(out/'decisions.parquet')
    assert cand[KEYS].equals(n[KEYS])
    n=n.merge(dec[KEYS+['matched_v4','matched_v5','matched_v5_correct']],on=KEYS,validate='1:1',how='left')
    assert n.matched_v5.notna().all()
    p=cand[Pcols].to_numpy();s=cand[Scols].to_numpy()
    ok=np.abs(p/n.P.to_numpy()[:,None]-1)<.05
    i=np.arange(len(n));full=ok[i,s.argmax(1)]
    sel=(n.positive&n.matched_v5).to_numpy()
    assert np.array_equal(full&sel,n.matched_v5_correct.to_numpy())
    miss=(n.positive&n.matched_v4&~ok[:,:3].any(1)).to_numpy()
    table=[]
    sets=dict(refit=(3,5),independent=(5,7),half=(7,8),double=(8,9),annual=(9,11),long=(11,15),additional=(3,15))
    for tag,(lo,hi) in sets.items():
        alt=s.copy();alt[:,lo:hi]=-1.
        assert np.all(alt.max(1)>=0)
        win=ok[i,alt.argmax(1)]
        for subset,flag in [('v5_selected',sel),('lost3',miss&sel)]:
            full_only=(full&~win&flag).sum()
            reduced_only=(~full&win&flag).sum()
            table.append(dict(subset=subset,origin=tag,n=flag.sum(),full=(full&flag).sum(),masked=(win&flag).sum(),
                             full_only=full_only,masked_only=reduced_only,net=full_only-reduced_only))
    a=pd.DataFrame(table)
    assert (a.full-a.masked==a.net).all()
    a.to_csv(out/'choices.csv',index=False)
    print('Candidate removal',which,len(a))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['historic','fresh'])
    choices(ap.parse_args().phase)
