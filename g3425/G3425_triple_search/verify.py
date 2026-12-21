from pathlib import Path
import numpy as np,pandas as pd,sys
root=Path(__file__).resolve().parent
d=root/'results'
q=pd.read_csv(d/'period_trials.csv.gz'); assert len(q)==81920
a=pd.read_csv(d/'rate_0_std_3.csv');obs=pd.read_csv(d/'peaks0.csv').stat.iloc[0]
t=a.threshold.iloc[0];assert sum(np.load(d/'exact0.npy')>t)==394
assert len(pd.read_csv(d/'pixel_trials.csv.gz'))==4096
b=pd.read_csv(d/'trials_0_std_3.csv.gz')
np.testing.assert_allclose(b.score,q.score,rtol=1e-6)
for row in a.itertuples():
 sub=q[(q.scenario==row.scenario)&(q.vsini==row.vsini)]
 assert len(sub)==4096
 assert np.isclose((sub.score>t).mean(),row.power)
 assert np.isclose((sub.score<=obs+1e-5).mean(),row.weak)
for k,limit in zip(['0_std_3','1_std_3','0_std_1','0_weak_3'],[[50,35],[50,25],[50,35],[35,10]]):
 r=pd.read_csv(d/f'rate_{k}.csv')
 assert list(r[r.upper95<.05].groupby('scenario').vsini.max())==limit
 print(k,'last tested passing rotation in each family',limit)
print('Nominal trial counts, weak fractions, powers, exact null count and grid limits verified.')
if '--rerun' in sys.argv:
 r=root/'source'/'clean'
 for j in (0,1):
  f=f'peaks{j}.csv'
  x=pd.read_csv(r/f).iloc[0];y=pd.read_csv(d/f).iloc[0]
  print('Observed result for run',j,'period, T, saved T',x.P,x.stat,y.stat)
  np.testing.assert_allclose([x.P,x.stat],[y.P,y.stat],rtol=.001)
 for f in ['rate_0_std_3.csv','rate_0_weak_3.csv','pixel.csv']:
  if (r/f).exists():
   x=pd.read_csv(r/f);y=pd.read_csv(d/f)
   print(f,'maximum absolute change in weak fraction',abs(x.weak-y.weak).max())
