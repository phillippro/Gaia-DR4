"""No survey data or model files are opened. Run python -B hybrid/tests_eval.py."""
import tempfile,unittest
from pathlib import Path
import numpy as np
import pandas as pd
import evaluation as ev


def toy(n=9, pairs=4, seed=19):
    gen=np.random.default_rng(seed)
    rows=[]
    for sid in range(n):
        for j in range(pairs):
            for y in [0,1]:
                x=dict(source_id=5835420000000000000+sid,region=f"00{sid%4}",trial=2*j+y,
                    pair=j,positive=bool(y),P=100 if y else np.nan,G=11+sid%4,
                    g_bin=sid%4,p_bin=j%5,m_bin=(j+sid)%5,
                    noise="synthetic" if j%2 else "empirical")
                x.update(oo=gen.random()<(.76 if y else .11),
                     ml=gen.integers(0,4)/3,hy=gen.integers(0,9)/8,
                     ml_deploy=gen.random()<.45, hy_deploy=gen.random()<.56)
                for m in ev.METHODS:
                    x[m+"_period"]=gen.choice([np.nan,100.,102.,105.,50.,200.])
                rows.append(x)
    return pd.DataFrame(rows)


def by_expansion(score, hashes, y, oo, weights, groups):
    """Independent slow reference including replicated controls at a split tie."""
    expanded=[(i,j) for i,num in enumerate(weights[groups]) for j in range(num)]
    controls=[item for item in expanded if not y[item[0]]]
    controls.sort(key=lambda item:(-score[item[0]],hashes[item[0]],item[1]))
    k=sum(int(oo[i]) for i,_ in controls)
    if k==len(controls):
        return k,sum(y[i] for i,_ in expanded)
    lim,copy=controls[k]
    split=k>0 and score[controls[k-1][0]]==score[lim]
    def sel(i,j):
        if score[i]!=score[lim]:return score[i]>score[lim]
        return split and (hashes[i],j)<(hashes[lim],copy)
    fp=sum(int(sel(*pair)) for pair in controls)
    if fp!=k:raise AssertionError("reference budget mismatch")
    return k,sum(int(sel(i,j)) for i,j in expanded if y[i])


class EvaluationTest(unittest.TestCase):
    def test_budget_and_reordering(self):
        t=toy()
        with tempfile.TemporaryDirectory() as dest:
            out=ev.evaluate(t,dest)
            other=ev.evaluate(t.sample(frac=1,random_state=44),dest)
            for k in out:pd.testing.assert_frame_equal(out[k],other[k])
            pd.testing.assert_frame_equal(pd.read_parquet(Path(dest)/'decisions.parquet'),out['decisions'])
            summary=out["summary"]
            eq=summary[(summary.protocol=="matched")&(summary.group=="all")]
            self.assertEqual(eq.fp.nunique(),1)
            self.assertEqual(eq.fp.iloc[0],int((~t.positive&t.oo).sum()))
            self.assertTrue(summary[summary.protocol=="within"].groupby("group").fp.nunique().eq(1).all())
            m=out["overlap"]
            z=m[(m.protocol=="matched")&(m.group=="all")]
            for method in ev.METHODS:
                for metric, count in [("detection","tp"),("recovery","correct"),("recovery1","correct1"),("fpr","fp")]:
                    self.assertEqual(z[(z[method]==1)&(z.metric==metric)].n.sum(),
                                     eq[eq.method==method].iloc[0][count])
            self.assertTrue(out['intervals'].n_boot.eq(2000).all())

    def test_zero_all_and_boundaries(self):
        t=toy(1,5)
        t.loc[t.positive,"oo_period"]=[100.,101.,95.,105.,np.nan]
        t.loc[t.positive,"oo"]=True
        t.loc[~t.positive,"oo"]=False
        t.loc[:,"ml"]=.5
        t.loc[t.positive,"hy"]=1.
        t.loc[~t.positive,"hy"]=0.
        with tempfile.TemporaryDirectory() as dest:
            u=ev.evaluate(t,dest)["summary"].query('group=="all" and protocol=="matched"').set_index("method")
            self.assertTrue(u.fp.eq(0).all())
            self.assertEqual(u.loc["ml","tp"],0)
            self.assertEqual(u.loc["hy","tp"],5)
            self.assertEqual(u.loc["oo","correct"],2)
            self.assertEqual(u.loc["oo","correct1"],1)
            t["oo"]=True
            u=ev.evaluate(t,dest)["summary"].query('group=="all" and protocol=="matched"')
            self.assertTrue(u.fp.eq(5).all() and u.tp.eq(5).all())

    def test_exact_cluster_weighted_cut(self):
        t=toy(17,6);y=t.positive.to_numpy()
        for scores in [t.ml.to_numpy(),t.hy.to_numpy(),np.full(len(y),1.0),
                       np.random.default_rng(4).normal(size=len(y))]:
            hashes=np.array([ev._key(a,b) for a,b in zip(t.source_id,t.trial)])
            rank=ev.Ranking(scores,y,hashes)
            for cluster in ['region','source_id']:
                groups,g=np.unique(t[cluster].to_numpy(),return_inverse=True)
                n=len(groups)
                w=np.random.default_rng(111).multinomial(n,[1./n]*n,100)
                for oo in [t.oo.to_numpy(),np.zeros(len(t),bool),np.ones(len(t),bool)]:
                    budget=w@np.bincount(g[~y&oo],minlength=n)
                    nneg=w@np.bincount(g[~y],minlength=n)
                    lim=rank.boot_limits(w,g,budget,nneg)
                    for j,weight in enumerate(w):
                        k,expected=by_expansion(scores,hashes,y,oo,weight,g)
                        self.assertEqual(k,budget[j])
                        got=weight[g[y&(rank.rank<lim[j])]].sum()
                        self.assertEqual(expected,got)

    def test_invalid_inputs(self):
        t=toy()
        with self.assertRaises(ValueError):ev._prepare(t.iloc[:-1])
        with self.assertRaises(ValueError):ev._prepare(t.assign(source_id=t.source_id.astype(float)))
        with self.assertRaises(ValueError):ev._prepare(t.assign(ml=np.nan))
        with self.assertRaises(ValueError):ev._prepare(pd.concat([t,t]))


if __name__=="__main__":
    unittest.main()
