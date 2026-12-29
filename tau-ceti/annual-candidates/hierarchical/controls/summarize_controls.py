import numpy as np,pandas as pd
from scipy.stats import binomtest
from pathlib import Path
ids=pd.read_csv('freeze.csv').source_id.tolist()
x=pd.concat([pd.read_csv('res/%d.csv'%s) for s in ids],ignore_index=True)
assert len(x)==6*len(ids)
t=pd.read_csv('colors.csv').set_index('source_id')
u=pd.read_csv('visits.csv.gz').groupby('source_id')[['g%d'%i for i in range(13)]].sum()
t['gate']=u.idxmax(axis=1).str[1:].astype(int)
t['switch']=(u>=3).sum(axis=1)>1
x['dG']=x.G-t.loc[x.target].G.values
x['dc']=x.c-t.loc[x.target].c.values
x['same_gate']=x.gate==t.loc[x.target].gate.values
x['same_switch']=x.switch==t.loc[x.target].switch.values
x['strength']=np.log1p(-x.raw)/np.log1p(-x.cut)
q=x[x.model==0].copy()
q['strict']=q.same_gate&q.same_switch&(abs(q.dG)<.5)&(abs(q.dc)<.3)
k=len(ids)*.01
scores=np.stack([np.load('res/%d.npy'%s) for s in ids])
def at(y,k):
 # Randomized tie-free operating point. Include exactly k controls in expectation.
 a=int(k); w=k-a
 z=np.sort(y)[::-1]
 return z[a],z[a+1],w
for j in range(6):
 b=x.model==j
 y=x.loc[b,'strength'].values
 h,l,w=at(y,k)
 def accept(z):return (1-w)*(z>h)+w*(z>l)
 x.loc[b,'onROC']=accept(y)
 assert abs(accept(y).sum()-k)<1e-6
 x.loc[b,'annROC']=accept(y)*x.loc[b,'period'].between(345,385)
 x.loc[b,['roc','rocAnalog']]=accept(scores[:,j]).mean(2)
 # Leave entire matched host group out when setting a control-derived threshold.
 target=x.loc[b,'target'].values
 for val in np.unique(target):
  train=y[target!=val]; test=target==val
  h,l,w=at(train,len(train)*.01)
  ix=b&x.target.eq(val)
  x.loc[ix,'cvFlag']=accept(y[test])
  x.loc[ix,'cvAnn']=accept(y[test])*x.loc[ix,'period'].between(345,385)
  x.loc[ix,'cvRecovery']=accept(scores[test,j,0]).mean(1)
x.to_csv('control_results.csv',index=False)
x[x.flag].to_csv('triggers.csv',index=False)
fields=['annual','flag','nullAnn','null','recovery','analog','a0','a1','a2','a3','onROC','annROC','roc','rocAnalog','cvFlag','cvAnn','cvRecovery']
rows=[]
for name,sel in [('all',q.G>0),('faint',q.G>16),('bright',q.G<=16),('switch',q.switch),('strict',q.strict),('balanced',q.G>0),('quiet',~q.source_id.isin(x[x.flag].source_id))]:
 d=x[x.source_id.isin(q[sel].source_id)]
 if not len(d):continue
 y=d.groupby(['target','model'])[fields].mean().groupby('model').mean() if name=='balanced' else d.groupby('model')[fields].mean()
 y['subset']=name;y['N']=len(d)//6;rows.append(y)
s=pd.concat(rows).reset_index()
s.to_csv('rates.csv',index=False)
rng=np.random.default_rng(2809)
out=[]
for name,sel in [('all',q.G>0),('faint',q.G>16),('strict',q.strict)]:
 d=x[x.source_id.isin(q[sel].source_id)]
 for col in ['recovery','analog','annual','flag','cvRecovery']:
  p=d.pivot(index='source_id',columns='model',values=col).astype(float)
  for j in [0,2,4,5]:
   diff=(p[3]-p[j]).values
   ci=np.percentile(rng.choice(diff,(5000,len(p))).mean(1),[2.5,97.5])
   plus=(diff>0).sum();minus=(diff<0).sum()
   out.append([name,col,j,diff.mean(),*ci,plus,minus,binomtest(plus,plus+minus).pvalue if plus+minus else 1])
pd.DataFrame(out,columns=['subset','metric','vs','delta','lo','hi','plus','minus','sign_p']).to_csv('paired.csv',index=False)
print(s[s.subset.isin(['all','faint'])].round(4).to_string(index=False))
print('hosts',q.target.nunique(),'strict',q[q.strict].target.nunique(),'visits',q.n.sum(),'G',q.G.min(),q.G.max(),'gate',q.groupby('gate').size().to_dict(),'strictN',q.strict.sum())
print('trigger sources',x[x.annual].groupby('source_id').model.apply(list))
