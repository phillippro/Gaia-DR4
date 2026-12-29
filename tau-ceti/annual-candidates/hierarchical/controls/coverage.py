import numpy as np,pandas as pd
t=pd.read_csv('colors.csv').set_index('source_id')
u=pd.read_csv('visits.csv.gz').groupby('source_id')[['g%d'%i for i in range(13)]].sum()
t['gate']=u.idxmax(axis=1).str[1:].astype(int)
t['switch']=(u>=3).sum(axis=1)>1
q=pd.read_csv('control_results.csv').query('model==0')
out=[]
for row in t.itertuples():
 dg=abs(q.G-row.G);dc=abs(q.c-row.c)
 mask=(dg<.5)&(dc<.3)&((q.G>16)==(row.G>16))
 m=mask&(q.gate==row.gate);strict=m&(q.switch==row.switch)
 out.append([row.Index,row.G,row.c,row.gate,row.switch,(q.target==row.Index).sum(),mask.sum(),m.sum(),strict.sum()])
c=pd.DataFrame(out,columns=['target','G','c','gate','switch','assigned','phot','gate_match','strict'])
c.to_csv('coverage.csv',index=False)
print((c.iloc[:,5:]>0).sum());print(c[c.gate_match==0].round(2).head(10))
