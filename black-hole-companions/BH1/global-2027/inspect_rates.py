import pandas as pd,numpy as np
x=pd.read_csv('rates.csv');d=[]
for label,g in x.groupby('case'):
 for j,h in g.groupby('truth'):
  row=[label,j]
  for col in ['alias','confirm']:
   v=h[col].values
   w=np.minimum.accumulate(v[::-1])[::-1];ok=np.flatnonzero(w>=.9)
   row.extend([ok[0]+4 if len(ok) else -1, v[-1]])
  d.append(row)
a=pd.DataFrame(d,columns='case j nAlias rAlias nConfirm rConfirm'.split());print(a.round(3).to_string(index=False));a.to_csv('minima.csv',index=False)
print(x[(x.case=='base') & x.epochs.isin([20,40,60,80,100,109])][['epochs','truth','alias','confirm','detect']].round(3).to_string(index=False))
