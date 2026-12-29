from search import *
from check import summarize
for f in glob.glob('res/*.result'):
 d=pd.read_csv(f)
 sid=Path(f).stem
 if Path(sid+'_tests.csv').exists():
  d=pd.read_csv(sid+'_tests.csv').iloc[:1].drop(columns='test')
 if Path(sid+"_refined.csv").exists():d=pd.read_csv(sid+"_refined.csv")
 if not d.converged.iloc[0] or not d.conv3.iloc[0]:
  import inspect
  exec(inspect.getsource(fit).replace('def fit(','def longer(').replace('max_nfev=80','max_nfev=400'))
  d=pd.DataFrame([longer(glob.glob('fits/'+sid+'_*')[0],int(d.B.iloc[0]))])
 d.to_csv(f,index=False)
summarize()
x=pd.read_csv('peaks.csv')
print('both',sum(x.converged&x.conv3),'minadj',x.bonferroni.min())
cat.assign(searched=cat.index.isin(x.source_id)).to_csv('coverage.csv')
