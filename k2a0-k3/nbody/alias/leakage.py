from scan import *
d=np.load('s3_0.npz');W=d['W'][:n];r=d['r'][:n];e=d['e'][:n]
Q=la.orth(W,rcond=1e-9)
def basis(f):return mat(f)[:,:n,:4]/e[:,None]
hf=np.arange(40.82,41.681,.01);H=basis(1/hf);U=fit(Q,H)
J=4000;Z=rng.normal(size=(n,J));obs=np.max(np.sum((U.transpose(0,2,1)@r)**2,1))
for hs in [[4],[4,6],[2,4,6,7]]:
 D=np.column_stack([f(i*ang) for i in hs for f in [np.sin,np.cos]])/e[:,None];D-=Q@(Q.T@D)
 B=la.orth(D);A=H[np.argmin(abs(hf-41.12))];A-=Q@(Q.T@A)
 x=np.linalg.pinv(D)@r;z=D@x
 print('scan',hs,'coeff',np.round(x*1000,2),'observed',obs,'solo',np.max(np.sum((U.transpose(0,2,1)@z)**2,1)),'share',np.linalg.norm(B.T@A@np.linalg.pinv(A)@r)**2/np.linalg.norm(A@np.linalg.pinv(A)@r)**2)
 for f in [0,.5,1]:
  v=(U.transpose(0,2,1).reshape(-1,n)@(Z+f*z[:,None])).reshape(len(hf),4,J)
  m=np.sum(v*v,1).max(0)
  print('strength',f,'local',np.mean(m>=obs),np.percentile(m,[50,95,99]))
for k in [3,22]:
 d=np.load('s%d_0.npz'%k);e=d['e'];Q=la.orth(d['W'],rcond=1e-9)
 data=d['r']
 def likelihood(P):
  A=fit(Q,mat(1/np.array(P))/e[:,None]).transpose(0,2,1)
  return np.sum((A@data)**2,1)
 f=np.linspace(11.60,11.8,801)
 powers=[]
 for j in [1,2,3,5]:
  powers.append(likelihood(f/j))
 total=[]
 for F in np.array_split(f,12):
  V=np.concatenate([mat(j/F)/e[:,None] for j in [3,5]],2)
  total.extend(np.sum((fit(Q,V).transpose(0,2,1)@data)**2,1))
 ii=np.argmax(total)
 print('harmonic pair',k,f[ii],total[ii],[q[ii] for q in powers])
 pd.DataFrame(dict(fund=f,joint=total,p1=powers[0],p2=powers[1],p3=powers[2],p5=powers[3])).to_csv('harmonic%d.csv'%k,index=False)
