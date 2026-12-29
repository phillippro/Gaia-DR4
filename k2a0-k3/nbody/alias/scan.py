from base import *
rng=np.random.default_rng(390234)
T=np.ptp(times);p=np.array([3.8960474,2.3414,41.29,12.06,69.8551])
def mat(f):
 w=2*pi*np.outer(f,times)
 a=np.stack((np.cos(w),np.sin(w)),axis=-1)
 D=np.zeros((len(f),len(times),6));D[:,:n,:2]=a[:,:n]*sa[:,None];D[:,:n,2:4]=a[:,:n]*ca[:,None];D[:,n:,4:]=a[:,n:]
 return D
def fit(Q,D):
 return np.linalg.qr(D-Q@(Q.T@D))[0]
def power(B,r):
 return np.sum((B.T@r)**2,axis=0)
def test(k,j,mc=False,al=False):
 tag=str(k)+'_'+str(j)+('al' if al else '')
 d=dict(np.load('s%d_%d.npz'%(k,j)));r,W,e=d['r'],d['W'],d['e']
 cut=n if al else len(r);dim=4 if al else 6
 W=W[:cut];r=r[:cut];e=e[:cut]
 Q=la.orth(W,rcond=1.e-9);u=r-Q@(Q.T@r)
 freq=np.unique(np.r_[np.arange(1/1500,.5,1/(6*T)),1/p,1/np.arange(40.82,41.6801,.01)])
 def design(f):return mat(f)[:,:cut,:dim]/e[:,None]
 M=design(1/p);B=fit(Q,M)
 vals=(B.transpose(0,2,1)@u)**2
 print(tag,'rank',Q.shape[1],'fixed',np.round(vals.sum(1),2),'AL columns first',np.round(vals[:,:4].sum(1),2),flush=True)
 if not al:
  print('partial',[(round(power(fit(Q,b[:,:4]),u),2).item(),round(power(fit(Q,b[:,4:]),u),2).item()) for b in M[:3]],flush=True)
  for a,b in [(0,1),(1,0),(2,3)]:
   print('cond',a,b,np.round(la.svdvals(B[a].T@B[b]),3),round(power(fit(np.c_[Q,B[a]],M[b]),u),3),flush=True)
 cols=[r[:,None]];sl={}
 def push(key,X):
  i=sum(y.shape[1] for y in cols);cols.append(X);sl[key]=slice(i,i+X.shape[1])
 if mc:
  J=2000
  push('white',rng.normal(size=(cut,J)))
  _,c=np.unique(np.floor(times[:cut]),return_inverse=True)
  v=u/np.sqrt(np.maximum(.01,1-(Q**2).sum(1)))
  push('wild',v[:,None]*rng.choice([-1,1],(max(c)+1,J))[c])
  for a in ([0,1] if k==22 else [2]):
   beta=np.linalg.lstsq(M[a]-Q@(Q.T@M[a]),u,rcond=None)[0]
   print('beta',a,beta,flush=True)
   for scale in [1.,.5]:
    phi=rng.uniform(0,2*pi,1000)
    rotated=np.array([np.cos(phi)*v+np.sin(phi)*w for v,w in zip(beta,np.stack([-beta[1::2],beta[::2]],axis=1).ravel())])
    push('inj%d_%.1f'%(a,scale),rng.normal(size=(cut,1000))+scale*M[a]@rotated)
 Y=np.hstack(cols)
 mx=np.zeros(Y.shape[1]);best=mx.copy();obs=[];win=np.zeros((len(p),Y.shape[1]))
 for g in np.array_split(freq,64):
  A=fit(Q,design(g)).transpose(0,2,1)
  Z=(A.reshape(-1,cut)@Y).reshape(len(g),dim,-1)
  P=np.einsum('ijk,ijk->ik',Z,Z)
  obs.extend(P[:,0]);m=P.max(0);best=np.where(m>mx,g[P.argmax(0)],best);mx=np.maximum(mx,m)
  for a,h in enumerate(p):
   ok=abs(g-1/h)<1/T
   if ok.any():win[a]=np.maximum(win[a],P[ok].max(0))
 print('best',1/best[0],mx[0],win[:,0],flush=True)
 pd.DataFrame(dict(f=freq,P=1/freq,power=obs)).to_csv('period'+tag+'.csv',index=False)
 if mc:
  np.savez('mc'+tag,mx=mx,best=best,win=win)
  for name,idx in sl.items():
   if name in ['white','wild']:
    print(name,'FAP full',np.mean(mx[idx]>=mx[0]),'at peaks global',np.round(np.mean(mx[idx]>=win[:,0,None],axis=1),4),'local',np.mean(win[:,idx]>=win[:,0,None],axis=1),'99',np.percentile(mx[idx],99),flush=True)
   else:
    a=int(name[3]);b=1-a if a<2 else 3
    print(name,'top',np.mean(abs(best[idx]-1/p[a])<1/T),'wrong',np.mean(abs(best[idx]-1/p[b])<1/T),'pair wrong',np.mean(win[b,idx]>win[a,idx]),'global det+right',np.mean((abs(best[idx]-1/p[a])<1/T)&(mx[idx]>np.percentile(mx[sl['white']],99))),flush=True)
if __name__=='__main__':
 for k in [22,3]:
  for j in range(3):test(k,j,j==0)
 test(3,0,True,True)
