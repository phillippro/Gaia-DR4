"""Leave one sky region out. Predict the residual field template amplitude, excluding the test source's residuals."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor as Boost
from pathlib import Path
root=Path(__file__).resolve().parent
d=pd.read_parquet(root/'../input/contrasts.parquet')
x=pd.read_parquet(root/'xp_features.parquet')
features=[arm+str(i).zfill(2) for arm in ('bp','rp') for i in range(15)]
x=x.dropna(subset=features).copy()
assert x.bp_basis_function_id.eq(0).all() and x.rp_basis_function_id.eq(1).all()
assert x.source_id.is_unique
# Estimate a diagnostic amplitude (training outcome only) from the baseline differences.
# Subtracting per-star weighted means limits contamination by persistent FoV offsets.
d=d[d.source_id.isin(x.source_id)].copy()
ids=d.source_id
sw=(1/d.sigma.clip(lower=.04)**2)
def center(v):return v-(v*sw).groupby(ids).transform('sum')/sw.groupby(ids).transform('sum')
u=center(d.dT)
v=center(d.dbase.clip(-.35,.35))
Q=(sw*u**2).groupby(ids).sum()
S=(sw*u*v).groupby(ids).sum()
cat=d.groupby(ids)[['region','G','colour','logg']].first().join(x.set_index('source_id')[features])
cat['proxy']=(S/(Q+25)).clip(-.6,.6)
assert cat.proxy.notna().all()
basics=['G','colour','logg']
null=cat[features].copy()
rng=np.random.default_rng(951)
# Placebo permutes spectra within region and coarse colour bins, as complete rows.
for _,a in cat.groupby(['region',np.floor(cat.colour.fillna(1.5)*5)]):
    null.loc[a.index]=cat.loc[rng.permutation(a.index),features].values
for tag,X in [('broad',cat[basics]),('XP',cat[basics+features]),('placebo',cat[basics].join(null))]:
    pred=pd.Series(index=cat.index,dtype=float)
    for r in sorted(cat.region.unique()):
        m=cat.region==r
        train=~m
        model=Boost(max_iter=75,max_leaf_nodes=9,learning_rate=.06,min_samples_leaf=36,l2_regularization=1.,random_state=2026,early_stopping=False)
        model.fit(X[train],cat.loc[train,'proxy'])
        pred[m]=model.predict(X[m])
    assert np.isfinite(pred).all()
    cat[tag]=pred
    d[tag]=d.dbase-ids.map(pred)*d.dT
cat[['region','G','colour','logg','proxy','broad','XP','placebo']].to_csv(root/'amplitudes.csv',float_format='%.9g')
out=[]
rng=np.random.default_rng(210)
for label,sel in [('all',d.G<16),('G_lt14',d.G<14),('G_ge14',d.G>=14),('red_bright',(d.G<14)&(d.colour>2.35))]:
    a=d[sel]
    for m,b in [('broad','dbase'),('XP','dbase'),('XP','broad'),('XP','placebo')]:
        f=a[[m,b]].abs()*1000
        z=f.groupby(a.region).mean()
        if label=='all' and b=='broad':z.to_csv(root/'regions.csv')
        g=f.groupby(a.source_id).mean()
        k=rng.integers(len(z),size=(20000,len(z)))
        lo,hi=np.percentile(100*(1-z[m].values[k].mean(1)/z[b].values[k].mean(1)),[2.5,97.5])
        out.append(dict(subset=label,model=m,base=b,nstar=len(g),n=len(f),regions=len(z),improved_regions=(z[m]<z[b]).sum(),mae_uas=z[m].mean(),base_uas=z[b].mean(),gain_pct=100*(1-z[m].mean()/z[b].mean()),lo=lo,hi=hi,star_gain_pct=100*(1-g[m].mean()/g[b].mean()),pair_gain_pct=100*(1-f[m].mean()/f[b].mean())))
r=pd.DataFrame(out)
print(r.round(5).to_string(index=False))
r.to_csv(root/'summary.csv',index=False,float_format='%.8f')
