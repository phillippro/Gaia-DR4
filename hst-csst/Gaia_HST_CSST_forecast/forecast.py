import numpy as np,pandas as pd
rng=np.random.default_rng(235)
def orb(t,P,e,M,b):
 m=(2*np.pi*t/P+M+np.pi)%(2*np.pi)-np.pi
 E=m+.85*e*np.sign(m)
 for _ in range(12):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
 return (np.cos(E)-e)[:,None]*b[:,:2]+(np.sin(E)*np.sqrt(1-e*e))[:,None]*b[:,2:4]
def predict(a,t):
 b=a[:,11:]
 return b[:,:2]+t*b[:,2:4]+orb(t,a[:,0],a[:,1],a[:,10],b[:,5:9])+orb(t*365.25,a[:,7],a[:,8],a[:,9],b[:,9:13])
rows=[]; stats=[]
for name in ['joint10','joint','joint100']:
 a=np.load(name+'.npy')
 yr=[2005.5,2028.5,2031.5,2034.5];p=[predict(a,y-2017.5) for y in yr]
 for y,z in zip(yr,p):
  rows.append([name,y,*np.percentile(z,[16,50,84],axis=0).ravel()])
 for idx in [[0],[1],[2],[3],[1,3],[0,1],[0,1,3]]:
  X=np.hstack([p[i] for i in idx]);T=rng.choice(len(X),500);err=rng.normal(size=X[T].shape)
  for sig in [5,10,20]:
   vals=[]
   for j,noise in zip(T,err):
    d=np.sum(((X-X[j])/sig-noise)**2,axis=1);d[j]=np.inf;w=np.exp(-.5*(d-d.min()));w/=w.sum()
    v=np.log(a[:,[0,4]]);s=np.sqrt(w@((v-w@v)**2))/v.std(0)
    vals.append([*s,1/(w@w)])
   stats.append([name,'+'.join(str(yr[i]) for i in idx),sig,*np.median(vals,axis=0),np.mean(np.array(vals)[:,2]<30)])
pd.DataFrame(rows,columns='prior year x16 y16 x50 y50 x84 y84'.split()).to_csv('forecast.csv',index=False)
pd.DataFrame(stats,columns='prior years sigma_mas lnP_sd_ratio lnM_sd_ratio median_ESS fraction_ESS_lt30'.split()).to_csv('precision.csv',index=False)
