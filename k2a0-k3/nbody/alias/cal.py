from scan import *
def null(k,j,only,hs):
 d=np.load('s%d_%d.npz'%(k,j));m=n if only else len(times);e=d['e'][:m];r=d['r'][:m];W=d['W'][:m]
 if hs:
  Z=np.column_stack([f(i*ang) for i in hs for f in [np.sin,np.cos]])
  W=np.c_[W,np.pad(Z,((0,m-n),(0,0)))/e[:,None]]
 Q=la.orth(W,rcond=1e-9)
 u=(r-Q@(Q.T@r))/np.sqrt(1-(Q**2).sum(1))
 _,g=np.unique(np.floor(times[:m]),return_inverse=True)
 J=2000;Y=np.c_[r,u[:,None]*rng.choice([-1,1],(g.max()+1,J))[g]]
 freq=np.unique(np.r_[np.arange(1/1500,.5,1/(6*T)),1/p,1/np.arange(40.82,41.6801,.01)])
 mx=np.zeros(J+1);per=mx.copy();s=np.zeros(3)
 for f in np.array_split(freq,64):
  H=mat(f)[:,:m,:4 if only else 6]/e[:,None];U=fit(Q,H);A=(U.transpose(0,2,1).reshape(-1,m)@Y).reshape(len(f),-1,len(mx))
  w=np.sum(A*A,axis=1);b=w.max(0);per=np.where(b>mx,1/f[w.argmax(0)],per);mx=np.maximum(mx,b)
  for h,P in enumerate(p[:3]):
   v=abs(f-1/P)<1/T
   if v.any():s[h]=max(s[h],w[v,0].max())
 return [k,j,only,str(hs),per[0],*s,*[(1+(mx[1:]>=v).sum())/(J+1) for v in s]]
if __name__=='__main__':
 rows=[]
 for k,only in [(3,1),(22,0)]:
  for j in range(3):
   for hs in ([],[4,6]):
    rows.append(null(k,j,only,hs));print(rows[-1],flush=True)
 pd.DataFrame(rows,columns='model chain al_only harm peak a b c fa fb fc'.split()).to_csv('calibrated.csv',index=False)
