import sys
mode=sys.argv[1]
exec(open('testfit.py').read().split('V=proj(X,R)')[0])
from scipy.linalg import block_diag
V=proj(X,R);W=block_diag(G,V)
if mode=='slow':A+=.04**2*kernel(t,100)
data=np.r_[a[:,7],y];nt=len(t);N=len(data)
def basis(p):
 w=2*np.pi*t/p;z=np.cos(w);q=np.sin(w)
 al=768.024*(p/365.25)**(2/3)*.122**(-2/3)*3.00349e-6
 return block_diag(al*np.array([s*z,c*z,s*q,c*q]).T,al/768.024*10879131/p*np.array([np.cos(2*np.pi*u/p),np.sin(2*np.pi*u/p)]).T)
def geom(i,o):
 d=np.cos(i);h=np.sin(i);l=np.sin(o);k=np.cos(o)
 return np.array([[l,k,k*d,-l*d,h,h*0],[k*d,-l*d,-l,-k,h*0,-h]]).transpose(2,0,1)
P=np.linspace(1200,3000,41);p0=1900.
i,o=np.meshgrid(np.arccos(np.linspace(-1,1,13)),np.arange(16)*np.pi/8)
L=geom(i.ravel(),o.ravel())
D=np.stack([basis(p) for p in P])
M=(D.transpose(0,2,1).reshape(-1,N)@W).reshape(len(P),6,N)
H=np.linalg.inv(L[None]@(M@D)[:,None]@L.transpose(0,2,1)[None])
def search(Y):
 out=[]
 for k in range(0,Y.shape[1],100):
  b=L[None]@(M@Y[:,k:k+100])[:,None]
  pars=H@b;score=(b*pars).sum(2)
  ii,jj=np.unravel_index(score.reshape(-1,score.shape[-1]).argmax(0),score.shape[:2]);kk=np.arange(len(ii))
  out.append(np.array([score[ii,jj,kk],P[ii],np.degrees(i.ravel()[jj]),np.linalg.norm(pars[ii,jj,:,kk],axis=1)]).T)
 return np.vstack(out)
obs=search(data[:,None])[0];print('obs',obs,flush=True)
Y=np.linalg.cholesky(block_diag(A,R))@rng.normal(size=(N,3000))
null=search(Y);cut=np.quantile(null[:2000,0],.99)
print('cut',cut,'validation',sum(null[2000:,0]>cut),'p',(1+sum(null[:,0]>=obs[0]))/3001,flush=True)
def residual(Z,C,y):
 U=np.linalg.solve(C,Z);return y-Z@np.linalg.solve(Z.T@U,U.T@y)
q=np.r_[residual(a[:,1:7],A,a[:,7]),residual(X,R,y)]
def signs(times,dt):
 _,j=np.unique(np.floor(times/dt),return_inverse=True)
 return rng.choice([-1,1],(len(np.unique(j)),1500))[j]
raw=q[:,None]*np.vstack([signs(t,120),signs(u,120)])
emp=search(raw)
cut=np.quantile(emp[:1000,0],.99)
print('sign 99%',np.quantile(emp[:,0],.99),'tail',(1+sum(emp[:,0]>=obs[0]))/1501,flush=True)
out={}
for inc in [35,70]:
 for mass in [3,6,10]:
  n=500;phase=rng.uniform(0,2*np.pi,n);node=rng.uniform(0,2*np.pi,n)
  coef=(geom(np.radians(np.full(n,inc)),node).transpose(0,2,1)@np.stack([np.cos(phase),np.sin(phase)],1)[:,:,None])[:,:,0]
  z=search(raw[:,1000:]+mass*basis(p0)@coef.T)
  ok=(z[:,0]>cut)&(abs(z[:,1]/p0-1)<.2)
  print(inc,mass,sum(z[:,0]>cut),ok.sum(),sum(ok&(abs(z[:,2]-inc)<15)),np.median(z,0),flush=True)
  out['i%dm%d'%(inc,mass)]=z
np.savez('block_'+mode+'.npz',obs=obs,null=null,emp=emp,**out)
