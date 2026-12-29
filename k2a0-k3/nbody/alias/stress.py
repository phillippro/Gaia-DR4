from scan import *
from scipy.signal import find_peaks
def proj(A):return la.orth(A,rcond=1.e-9)
def test(k,extra,al):
 d=np.load('s%d_0.npz'%k);m=n if al else len(times);r=d['r'][:m];e=d['e'][:m];W=d['W'][:m]
 D=np.column_stack([f(j*ang) for j in [2,4,6,7] for f in (np.sin,np.cos)])
 D=np.pad(D,((0,m-n),(0,0)))/e[:,None]
 def design(f):return mat(f)[:,:m,:4 if al else 6]/e[:,None]
 B=design(1/np.array([41.12,41.29,5.7707577,3.8960474,2.3414,7.367119]))
 def stats(A):
  Q=proj(A);res=r-Q@(Q.T@r)
  groups=np.floor(times[:m])
  cv=0.
  for j in np.unique(groups):
   v=groups==j;R=Q[v];cv+=np.linalg.norm(np.linalg.solve(np.eye(v.sum())-R@R.T,res[v]))**2
  return [res@res,cv,Q.shape[1]]
 if al and extra:
  for f in ([],[0],[1],[2],[3],list(range(4))):
   H=np.c_[W,D[:,np.repeat(f,2).astype(int)*2+np.tile([0,1],len(f))]]
   print('harm',f,'base,41,5.77',np.round([stats(H),stats(np.c_[H,B[0]]),stats(np.c_[H,B[2]])],2),flush=True)
 Q0=proj(W);Q=proj(np.c_[W,D]) if extra else Q0
 for v in (0,2):
  R=fit(Q,B[v]);other=fit(Q,B[2-v]);print('confusion',k,extra,al,v,np.round(la.svdvals(R.T@other),3),power(R,r),power(fit(np.c_[Q,other],B[v]),r))
 rng=np.random.default_rng(709)
 J=1500
 def noise(j):return rng.normal(size=(m,j))
 if al:
  u=r-Q@(Q.T@r);v=u/np.sqrt(1-(Q**2).sum(1));_,g=np.unique(np.floor(t),return_inverse=True)
  Y=[r[:,None],noise(J),v[:,None]*rng.choice([-1,1],(g.max()+1,J))[g]]
  for id in (0,2):
   H=B[id];coef=np.linalg.lstsq(H-Q0@(Q0.T@H),r-Q0@(Q0.T@r),rcond=None)[0]
   phi=rng.uniform(0,2*pi,J)
   rot=np.outer(coef,np.cos(phi))+np.outer(np.stack([-coef[1::2],coef[::2]],axis=1).ravel(),np.sin(phi))
   Y.append(noise(J)+H@rot)
 else:
  Y=[r[:,None]]
  for P in (3.896,2.341,11.7):
   dt=times[n:,None]-times[None,n:];jit=state(k,0)[1][state(k,0)[0].N+2:][:3]
   sc=np.r_[np.repeat(np.exp(jit[1]),len(tr)),np.repeat(np.exp(jit[2]),4)]/e[n:]
   cov=np.diag(1-sc**2)+np.outer(sc,sc)*np.cos(dt*2*pi/P)*np.exp(-.5*(dt/(4*P))**2)
   z=noise(J);z[n:]=np.linalg.cholesky(cov)@z[n:];Y.append(z)
 Y=np.hstack(Y);mx=np.zeros(Y.shape[1]);best=mx.copy();win=np.zeros((6,len(mx)))
 freq=np.unique(np.r_[np.arange(1/1500,.5,1/(6*T)),1/np.array([41.12,41.29,5.7707577,3.8960474,2.3414,7.367119]),1/np.arange(40.82,41.6801,.01)])
 for g in np.array_split(freq,64):
  H=fit(Q,design(g));V=(H.transpose(0,2,1).reshape(-1,m)@Y).reshape(len(g),-1,len(mx));P=np.einsum('ijk,ijk->ik',V,V)
  z=P.max(0);best=np.where(z>mx,g[P.argmax(0)],best);mx=np.maximum(mx,z)
  for j,q in enumerate([41.12,41.29,5.7707577,3.8960474,2.3414,7.367119]):
   ok=abs(g-1/q)<1/T
   if ok.any():win[j]=np.maximum(win[j],P[ok].max(0))
 print('obs',k,extra,al,np.round(win[:,0],3),flush=True)
 for j in range((len(mx)-1)//J):
  sl=slice(1+j*J,1+(j+1)*J)
  print(j,'FAP',np.round((mx[sl]>=win[:,0,None]).mean(1),4),'top',np.round([np.mean(abs(best[sl]-1/q)<1/T) for q in [41.12,5.7707577]],3),'41beat5',np.mean(win[0,sl]>win[2,sl]),flush=True)
 np.savez('stress%d%d%d'%(k,extra,al),best=best,mx=mx,win=win)
if __name__=='__main__':
 for k,ex,al in [(3,1,1),(3,0,1),(22,0,0),(22,1,0)]:test(k,ex,al)
