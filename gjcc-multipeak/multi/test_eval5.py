"""No survey data or model files are opened. Run python -B multi/test_eval5.py."""
import tempfile,unittest
from pathlib import Path
import numpy as np
import pandas as pd
import evaluation5 as ev


def toy(n=9, pairs=4, seed=19):
    gen=np.random.default_rng(seed)
    rows=[]
    for sid in range(n):
        for j in range(pairs):
            for y in [0,1]:
                x=dict(source_id=5835420000000000000+sid,region=f"00{sid%4}",trial=2*j+y,
                    pair=j,positive=bool(y),P=100 if y else np.nan,G=11+sid%4,
                    e=[0.,.3,.6,.8][j%4] if y else np.nan,
                    g_bin=sid%4,p_bin=j%5,m_bin=(j+sid)%5,
                    noise="synthetic" if j%2 else "empirical")
                x.update(oo=gen.random()<(.76 if y else .11),
                     v4=gen.integers(0,4)/3,v5=gen.integers(0,9)/8,
                     v4_deploy=gen.random()<.45, v5_deploy=gen.random()<.56)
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
        t.loc[:,"v4"]=.5
        t.loc[t.positive,"v5"]=1.
        t.loc[~t.positive,"v5"]=0.
        with tempfile.TemporaryDirectory() as dest:
            u=ev.evaluate(t,dest)["summary"].query('group=="all" and protocol=="matched"').set_index("method")
            self.assertTrue(u.fp.eq(0).all())
            self.assertEqual(u.loc["v4","tp"],0)
            self.assertEqual(u.loc["v5","tp"],5)
            self.assertEqual(u.loc["oo","correct"],2)
            self.assertEqual(u.loc["oo","correct1"],1)
            t["oo"]=True
            u=ev.evaluate(t,dest)["summary"].query('group=="all" and protocol=="matched"')
            self.assertTrue(u.fp.eq(5).all() and u.tp.eq(5).all())

    def test_exact_cluster_weighted_cut(self):
        t=toy(17,6);y=t.positive.to_numpy()
        for scores in [t.v4.to_numpy(),t.v5.to_numpy(),np.full(len(y),1.0),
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

    def test_paired_eccentricity(self):
        t=toy(2,4)
        # Same host and pair number used in two backgrounds. Eccentricities
        # differ so any accidental cross-background join is detected.
        t["pair"]=t["pair"]//2
        t.loc[~t.positive,"e"]=.4
        prepared=ev._prepare(t.sample(frac=1, random_state=22))
        self.assertTrue((prepared.e_bin==prepared.trial//2).all())
        x=prepared.loc[prepared.positive].copy()
        x["e"]=[0.,np.nextafter(.3,0.),.3,np.nextafter(.6,0.),
                .6,np.nextafter(.8,0.),.8,np.nextafter(1.,0.)]
        t.loc[t.positive,"e"]=x.e.to_numpy()
        with tempfile.TemporaryDirectory() as dest:
            out=ev.evaluate(t,dest)
            s=out["summary"]
            for protocol in ["matched","deploy"]:
                for m in ev.METHODS:
                    rows=s[(s.protocol==protocol)&(s.method==m)]
                    sub=rows[rows.group.str.startswith("e_bin_")]
                    self.assertEqual(set(sub.group),{f"e_bin_{j}" for j in range(4)})
                    self.assertTrue(sub.n_pos.eq(2).all() and sub.n_neg.eq(2).all())
                    for k in ["tp","fp","correct","correct1","unfiltered_match"]:
                        self.assertEqual(sub[k].sum(),rows[rows.group=="all"][k].iloc[0])
        for invalid in [-.1,np.nan,1.,np.inf]:
            bad=t.copy()
            bad.loc[t.positive,"e"]=invalid
            with self.assertRaises(ValueError):ev._prepare(bad)

    def test_deploy_does_not_recalibrate(self):
        t=toy()
        t["v4_deploy"]=False
        t["v5_deploy"]=True
        for s in ["v4","v5"]:
            t.loc[t.positive,s+"_period"]=100.
        with tempfile.TemporaryDirectory() as dest:
            out=ev.evaluate(t,dest)
            s=out["summary"].query("protocol=='deploy' and group=='all'").set_index("method")
            self.assertEqual(s.loc["v4","fp"],0)
            self.assertEqual(s.loc["v5","fp"],len(t)//2)
            self.assertEqual(s.loc["v5","recovery"],1.)
            self.assertEqual(s.loc["v4","recovery"],0.)
            intervals=out["intervals"]
            d=intervals.query("protocol=='deploy' and metric=='recovery' and comparison=='v5-v4'")
            self.assertEqual(set(d.cluster),{"source_id","region"})
            self.assertTrue(d[["estimate","lo","hi"]].eq(1.).all().all())

    def test_invalid_inputs(self):
        t=toy()
        with self.assertRaises(ValueError):ev._prepare(t.iloc[:-1])
        with self.assertRaises(ValueError):ev._prepare(t.assign(source_id=t.source_id.astype(float)))
        with self.assertRaises(ValueError):ev._prepare(t.assign(v4=np.nan))
        with self.assertRaises(ValueError):ev._prepare(pd.concat([t,t]))


if __name__=="__main__":
    unittest.main()
