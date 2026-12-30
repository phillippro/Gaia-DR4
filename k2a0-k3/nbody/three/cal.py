from search import *
from pull import ids
def trig(a):return np.stack([f(k*a) for k in range(2,8) for f in [np.sin,np.cos]],axis=1)
for i,sid in enumerate(ids.split(',')):
 info=[];Q=[];R=[]
 def gate(s):
  g=fits.getdata(glob.glob(f'fits/{s}_*')[0]).gates[:,1:10].flatten()
  return np.unique(g,return_counts=True)[0][np.unique(g,return_counts=True)[1].argmax()]
 gt=gate(sid)
 for s in pd.read_csv(f'field{i}.csv').Source:
  if not glob.glob(f'fits/{s}_*'):continue
  t,a,y,e,p=load(glob.glob(f'fits/{s}_*')[0],s)
  if len(t)<30:continue
  X=np.array([np.sin(a),np.cos(a),p,t*np.sin(a)/365,t*np.cos(a)/365]).T
  Y=np.c_[y,trig(a)]
  Y-=X@np.linalg.lstsq(X,Y,rcond=None)[0]
  rms=np.std(Y[:,0]);w=1/(e*e+max(.035,rms)**2)*(1 if gate(s)==gt else .25)
  if rms>.4:continue
  H=Y[:,1:];Q.append((H.T*w)@H);R.append((H.T*w)@Y[:,0]);info.append([s,gate(s),rms])
 C=np.linalg.inv(sum(Q)+np.eye(12)/.05**2);u=C@sum(R)
 np.savetxt(f'corr{i}',np.vstack([u,C]));pd.DataFrame(info,columns=['id','gate','rms']).to_csv(f'used{i}.csv',index=False)
 a=np.loadtxt(f'al{i}')[:,1];print(i,len(info),gt,sum(x[1]==gt for x in info),np.std(trig(a)@u),u)
