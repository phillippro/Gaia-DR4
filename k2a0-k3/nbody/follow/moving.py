from tod import *
from itertools import permutations
X,Y,T=data()
d=pd.read_csv('pred.csv')
B,Cv=[d.pivot(index='id',columns='mjd',values=k) for k in ['BA','CA']]
rows=[]
rng=np.random.default_rng(142)
def project(y):
 r=y-(y@Q)@Q.T
 return r-r.mean(axis=-2,keepdims=True)
def lines(t,v):return project(T[t](X-v[...,None]))
def fit(y,b,c):
 M=np.stack([b.flatten(),c.flatten()],axis=1)
 return np.linalg.lstsq(M,y.ravel(),rcond=None)[0]
for lsf in [0,1]:
 a=Y.mean(axis=0);dx=C*np.log(10)*6e-6
 # spline derivatives from a clean primary, not adjacent masked points
 fields=[np.ones(len(X)),a,T[0](X,1)]
 if lsf:fields.append(T[0](X,2))
 Q=np.linalg.qr(np.array(fields).T)[0]
 y=project(Y)
 for t in [7,6,8,4]:
  for k in B.index:
   b,c=lines(t,B.loc[k].values),lines(t,Cv.loc[k].values)
   f=fit(y,b,c)
   inj=fit(.82*y+.18*lines(8 if t!=8 else 7,Cv.loc[k].values),b,c)
   rows.append([lsf,t,k,*f,*inj])
  if t!=7:continue
  b,c=lines(t,B.median().values),lines(t,Cv.median().values)
  M=np.stack([b,c]);f=fit(y,b,c)
  # spectral block bootstrap
  blocks=((X-X.min())//400).astype(int)
  ids=np.unique(blocks)
  mm=[];my=[]
  for h in ids:
   z=M[:,:,blocks==h].reshape(2,-1)
   mm.append(z@z.T);my.append(z@y[:,blocks==h].ravel())
  w=rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=2000)
  boot=np.linalg.solve((w@np.array(mm).reshape(-1,4)).reshape(-1,2,2),(w@np.array(my))[:,:,None])[:,:,0]
  perm=np.array([fit(y[list(p)],b,c) for p in permutations(range(4))])
  print(lsf,'median track',f,'bootstrap',np.percentile(boot,[16,84],axis=0),'permutation >=',np.sum(perm>=perm[0],axis=0))
  np.savetxt('boot%d.txt'%lsf,boot)
r=pd.DataFrame(rows,columns='lsf t id B C injB injC'.split());r.to_csv('moving.csv',index=False)
print(r.groupby(['lsf','t'])[['B','C','injC']].median());print(r.query('t==7').groupby('lsf')[['B','C','injC']].quantile([.16,.84]))
