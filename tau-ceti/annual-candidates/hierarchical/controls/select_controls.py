import pandas as pd,numpy as np,glob
a=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob('../db/*/*/control*.parquet'))],ignore_index=True).rename(columns={'phot_g_mean_mag':'G','bp_rp':'c'})
x=pd.read_csv('colors.csv')
exclude=set(x.source_id)|set(pd.read_csv('refs.csv').id)|set(pd.read_csv('training.csv').id)
a=a[(~a.source_id.isin(exclude)) & (a.ruwe.between(.8,1.1)) & a.ipd_frac_multi_peak.eq(0)&a.c.notna()].drop_duplicates('source_id')
out=[];used=set()
for k in range(17):
 for t in x.sample(frac=1,random_state=k).itertuples():
  if k>=10 and t.G<16:continue
  score=((a.G.values-t.G)/.25)**2+((a.c.values-t.c)/.20)**2
  score[(a.G.values>16)!=(t.G>16)]=1e10
  for i in np.argpartition(score,250)[:251][np.argsort(score[np.argpartition(score,250)[:251]])]:
   if i not in used and score[i]<12:
    used.add(i);out.append([i,t.source_id,k]);break
z=a.iloc[[u[0] for u in out]].copy();z['target']=[u[1] for u in out];z['round']=[u[2] for u in out];z.to_csv('plan.csv',index=False);print(len(z))
