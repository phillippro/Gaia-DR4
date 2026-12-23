"""Distinguish flagging many visits of a problematic star from identifying its worst visits."""
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
d=pd.read_parquet('pair_predictions.parquet')
d['extreme']=d.absz>5
out=[]
for col in [k for k in d.columns if k.startswith('score_')]:
    cut=d.groupby('region')[col].rank(ascending=False,method='first')<=np.ceil(.05*d.groupby('region')[col].transform('size'))
    rows=[]
    for sid,g in d.groupby('source_id'):
        nbad=int(g.extreme.sum())
        if nbad==0: continue
        local=g[col].rank(ascending=False,method='first')<=np.ceil(.05*len(g))
        rows.append(dict(model=col[6:],source_id=sid,region=g.region.iloc[0],n=len(g),extreme=nbad,
               auc=roc_auc_score(g.extreme,g[col]) if nbad<len(g) else np.nan,
               nreviewed=int(cut.loc[g.index].sum()),caught=int((cut.loc[g.index]&g.extreme).sum()),
               localcatch=int((local&g.extreme).sum())))
    out+=rows
    t=pd.DataFrame(rows)
    print(col,'mixed stars',t.auc.count(),'mean within-star AUC',round(t.auc.mean(),4),'median',round(t.auc.median(),4),
          'all pairs flagged stars',sum(t.nreviewed==t.n),'mean star recall',round((t.caught/t.extreme).mean(),4))
r=pd.DataFrame(out);r.to_csv('within.csv',index=False,float_format='%.8f')
g=r.pivot(index='source_id',columns='model',values='caught'); rng=np.random.default_rng(76);ind=rng.integers(len(g),size=(20000,len(g)))
n=r[r.model=='scatter'].set_index('source_id').loc[g.index,'extreme'].values
for a,b in [('logit_ipd','scatter'),('ccd_ipd','scatter'),('logit_ipd','ccd_ipd')]:
    delta=(g[a]-g[b]).values
    print(a,b,'relative recall difference in pp, clustered sensitivity',100*delta.sum()/n.sum(),np.percentile(100*delta[ind].sum(1)/n[ind].sum(1),[2.5,97.5]))
