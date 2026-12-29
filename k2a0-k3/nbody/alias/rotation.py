from phot import *
from scipy.linalg import block_diag
def test(keys):
 a=pd.read_csv('phot.csv');rows=[];hs=[]
 for key in keys:
  z=a[a.key==key];x=z.time.values;y=z.ppt.values;H=np.vander((x-x.mean())/np.ptp(x),3)
  Q=np.linalg.qr(H)[0];sig=np.std(y-Q@(Q.T@y))
  rows.append((x,y/sig));hs.append(Q)
 Q=block_diag(*hs);x,y=np.vstack([np.array(r).T for r in rows]).T
 R=y-Q@(Q.T@y);_,g=np.unique(np.floor((x-x.min())/.75),return_inverse=True)
 J=3000;noise=R[:,None]*rng.choice([-1,1],(g.max()+1,J))[g]
 out=[]
 for p in [3.8960474,2.3414,5.7707577,7.367119,11.7]:
  phase=2*np.pi*x/p
  B=block_diag(*[np.c_[np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)] for t,w in rows])
  sig=np.repeat([np.std(a[a.key==k].ppt.values-q@(q.T@a[a.key==k].ppt.values)) for k,q in zip(keys,hs)],[len(z[0]) for z in rows])
  for coherent in [0,1]:
   U=np.c_[np.sin(phase),np.cos(phase)] if coherent else B
   V=U/sig[:,None];V-=Q@(Q.T@V);B1=np.linalg.qr(V)[0]
   obs=np.linalg.norm(B1.T@y)**2
   ny=B1.T@noise;ns=(ny**2).sum(0)
   ph=rng.uniform(0,2*np.pi,(V.shape[1]//2,J))
   Z=B1.T@V@np.stack([np.cos(ph),np.sin(ph)],1).reshape(V.shape[1],J)
   lev=np.quantile(ns,.99);h=next((v for v in np.arange(.01,4.01,.01) if np.mean(((ny+v*Z)**2).sum(0)>lev)>=.9),np.nan)
   out.append([keys[0],p,coherent,obs,(1+np.sum(ns>=obs))/(J+1),h])
 return out
if __name__=='__main__':
 ans=test(['PDCSAP25','PDCSAP51','PDCSAP52'])+test(['FFI2.6_'+str(k) for k in [25,51,52,78,79]])
 d=pd.DataFrame(ans,columns='type period coherent power fap ppt90'.split());d.to_csv('rotation.csv',index=False);print(d.round(5).to_string(index=False))
