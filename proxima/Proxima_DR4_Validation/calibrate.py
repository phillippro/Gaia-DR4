import numpy as np,pandas as pd
d=pd.read_csv('field.csv');t=pd.read_csv('target.csv');groups=[]
for id,a in d.groupby('id'):
 if len(a)>45 and np.median(abs(a.res))<.18:groups.append(a)
def predict(a,gg):
 mat=[]
 for b in gg:
  if a.id.iloc[0]==b.id.iloc[0]:continue
  dt=np.abs(a.time.values[:,None]-b.time.values);i=dt.argmin(1)
  mask=(dt.min(1)<40)&(np.cos(np.deg2rad(a.theta.values-b.theta.values[i]))>.999)&(abs(b.res.values[i])<.5)
  mat.append(np.where(mask,b.res.values[i],np.nan))
 x=np.array(mat);n=np.isfinite(x).sum(0)
 return np.nansum(x,0)/np.maximum(n,1),n
allx=[]
for a in groups:
 x,n=predict(a,groups);m=(n>=5)&(abs(a.res.values)<.5)
 allx.append([np.sum(x[m]**2),x[m]@a.res.values[m],np.sum(a.res.values[m]**2),m.sum()])
v=np.array(allx);xx,xy,yy,N=v.sum(0);beta=xy/xx
bs=(v.sum(0)[1]-v[:,1])/(v.sum(0)[0]-v[:,0])
print('stars',len(groups),'N',N,'beta',beta,'loo slope range',bs.min(),bs.max(),'rms',np.sqrt(yy/N),np.sqrt(np.sum(v[:,2]-2*bs*v[:,1]+bs**2*v[:,0])/N))
x,n=predict(t,groups);x[n<5]=0
print('matches',np.percentile(n,[0,10,50,90,100]),'eligible',sum(n>=5),'target rms',np.std(t.res),np.std(t.res-beta*x),'correction rms',np.std(beta*x),'corr',np.corrcoef(t.res,x)[0,1])
t['count']=n;t['estimate']=x;t['correction']=beta*x;t.to_csv('calibration.csv',index=False)
a=np.loadtxt('al.txt');a[:,7]-=beta*x;np.savetxt('cal.txt',a)
