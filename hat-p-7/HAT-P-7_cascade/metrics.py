import numpy as np,pandas as pd,glob
D=pd.read_csv('draws.csv')
r=[]
for path in sorted(glob.glob('long/t*.csv')):
 k,B=map(int,path.split('/t')[1][:-4].split('_'))
 x=np.loadtxt(path,delimiter=',',ndmin=2)
 for label,p in [('qc10',x[:,5]*(1-x[:,6])<10),('e04',x[:,2]>.4),('e08',x[:,2]>.8)]:
  if p.any():
   j=np.where(p)[0][0];r.append([k,B,label,*x[j],np.max(x[:j+1,4])])
t=pd.DataFrame(r,columns='k B event time a e q I ac ec Imax'.split());print(t.round(3).to_string(index=False));t.to_csv('events.csv',index=False)
h=pd.read_csv('uniform/result.csv').join(D[['qc','ecc']],on='k')
s=h[h.qc>10].copy()
for v in [8,9,10]:
 print(v,s[s.qcmin<v].groupby('B').size())
print('e',s[s.ebmax>.4].groupby('B').size())
print('half',pd.read_csv('half/result.csv')[['k','status','t','ebmax','qcmin']].round(2))
