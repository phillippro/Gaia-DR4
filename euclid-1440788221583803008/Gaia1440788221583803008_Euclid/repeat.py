import numpy as np,emcee,sys
np.random.seed(873)
mode=sys.argv[1];inner='single' not in mode
t,x,y,p,z,s,n=np.loadtxt('AL.txt').T
if 'joint' in mode:
 a=np.atleast_2d(np.loadtxt('positions.txt'))
 for r in a:
  if r[3]<5: continue
  t=np.r_[t,r[0],r[0]];x=np.r_[x,1,0];y=np.r_[y,0,1];p=np.r_[p,r[1:3]];z=np.r_[z,np.median(r[8:].reshape(-1,2),axis=0)];s=np.r_[s,[float(sys.argv[2])]*2]
base=np.array([x,y,t*x,t*y,p]).T
def orbit(P,e,M):
 m=(2*np.pi*t/P[:,None]+M[:,None]+np.pi)%(2*np.pi)-np.pi
 e=e[:,None];E=m+.85*e*np.sign(m)
 for i in range(7):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
 u=np.cos(E)-e;v=np.sin(E)*np.sqrt(1-e**2)
 return np.stack([u*x,u*y,v*x,v*y],axis=-1)
def calc(q,draw=False):
 a,e,f,j=q[:,:4].T
 D=np.concatenate([np.broadcast_to(base,(len(q),*base.shape)),orbit(np.exp(a),e,f)]+([orbit(q[:,4]/365.25,q[:,5],q[:,6])] if inner else []),axis=2)
 prior=np.array([1000,1000,200,200,100]+[float(sys.argv[3])]*4+([2]*4 if inner else []))
 var=s**2+np.exp(2*j[:,None]);W=D.transpose(0,2,1)/var[:,None,:];A=W@D+np.diag(prior**-2)
 b=np.linalg.solve(A,(W@z)[...,None])[...,0]
 if draw:
  return b+np.linalg.solve(np.linalg.cholesky(A).transpose(0,2,1),np.random.randn(*b.shape,1))[...,0]
 return -.5*(((z-(D@b[...,None])[...,0])**2/var+np.log(var)).sum(1)+((b/prior)**2).sum(1)+np.linalg.slogdet(A)[1])
def lp(q):
 a,e,f,j=q[:,:4].T
 k=(a>np.log(4))&(a<np.log(100))&(e>0)&(e<.97)&(abs(f)<np.pi)&(j>-4.6)&(j<0)
 if inner:k&=(abs(q[:,4]-46.1)<.8)&(q[:,5]>0)&(q[:,5]<.97)&(abs(q[:,6])<np.pi)
 l=np.full(len(q),-np.inf)
 if k.any():l[k]=calc(q[k])
 return l
N=64
q=np.random.uniform([1.5,.01,-3,-2.5]+([45.9,.25,-2.6] if inner else []),[4.1,.85,3,-.6]+([46.3,.96,-.4] if inner else []),(N,7 if inner else 4))
sam=emcee.EnsembleSampler(N,q.shape[1],lp,vectorize=True,moves=[(emcee.moves.DEMove(),.35),(emcee.moves.StretchMove(),.65)])
sam.run_mcmc(q,2300)
q=sam.get_chain(discard=900,thin=10,flat=True)
b=np.vstack([calc(i,True) for i in np.array_split(q,70)])
sv=np.linalg.svd(b[:,5:9].reshape(-1,2,2),compute_uv=False);amp=sv[:,0];inc=np.rad2deg(np.arccos(np.linalg.det(b[:,5:9].reshape(-1,2,2))/amp**2))
P=np.exp(q[:,0]);K=amp/b[:,4]/P**(2/3)
m=K
for i in range(30):m=K*(.3+m)**(2/3)
out=np.c_[P,q[:,1],inc,amp,m,b[:,4],np.exp(q[:,3]),q[:,4:],q[:,2],b]
np.save(mode,out)
print(mode,len(t),np.mean(sam.acceptance_fraction),np.round(np.percentile(out[:,:10],[16,50,84],axis=0),4),flush=True)
