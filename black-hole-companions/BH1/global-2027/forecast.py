from design27 import *
from scipy.special import logsumexp
import multiprocessing as mp
def baseline(n):
 a=np.arange(len(tb));center=np.array([g.alt.idxmax() for k,g in tb.groupby('night')])
 ix=center[np.linspace(0,len(center)-1,min(len(center),n)).round().astype(int)]
 return ix
def sims(args):
 label,err,K,gp,kind=args
 ix=pd.read_csv('rank.csv').slot.to_numpy() if kind!='meridian' else baseline(66)
 if kind=='random':ix=np.random.default_rng(58).permutation(tb.groupby('night').sample(n=1,random_state=89).index)
 day=time[ix];nt=len(ix);L=np.linalg.cholesky(cov(err,gp)[np.ix_(ix,ix)])
 rng=np.random.default_rng(27009)
 # Independent future test, Gaussian prior on both sine coefficients. Integrate unknown offset.
 ntrial=384
 A=[];groups=[]
 for j in range(3):
  mask=(q[:,0]==j)&np.isfinite(v[:,0])&(abs(np.cos(q[:,4]))<.95)
  idx=rng.choice(np.flatnonzero(mask),ntrial,replace=False)
  P=q[idx,1];e=q[idx,2];inc=q[idx,4]
  ax=(P/365.25)**(2/3)*mass/(M+mass)**(2/3)
  k=2*pi*1731.45684*ax*np.sin(inc)/P/np.sqrt(1-e*e)
  sig=v[idx,n:][:,ix]/k[:,None]
  if kind=='sine':sig=np.sin(2*pi*day[None,:]/P[:,None]+rng.uniform(0,2*pi,(ntrial,1)))
  A.append(sig*K);groups.extend([j]*ntrial)
 A.append(np.zeros((ntrial,nt)));groups.extend([3]*ntrial)
 Y=solve_triangular(L,np.vstack(A).T,lower=True)+rng.normal(size=(nt,4*ntrial))
 # Midpoint frequencies within each band
 F=(cent[:,None]+np.linspace(-width,width,21)).ravel()
 X=solve_triangular(L,np.c_[np.ones(nt),np.sin(2*pi*day[:,None]*F),np.cos(2*pi*day[:,None]*F)],lower=True)
 G=np.zeros((len(F),2,2));G[:,0,0]=G[:,1,1]=1/25
 h=np.zeros((len(F),2,Y.shape[1]));den=0;sy=0;sx=0
 out=[]
 for j in range(nt):
  a=X[j,0];b=X[j,1:].reshape(2,-1).T
  if j:
   u=b-a*sx/den;r=Y[j]-a*sy/den;coef=den/(den+a*a)
   G+=coef*u[:,:,None]*u[:,None,:];h+=coef*u[:,:,None]*r
  den+=a*a;sy+=a*Y[j];sx+=a*b
  if j<3:continue
  H=np.linalg.inv(G)
  val=.5*(np.einsum('fij,fjk,fik->fk',H,h,h)-np.log(np.linalg.det(G)*625)[:,None])
  bf=logsumexp(val.reshape(3,-1,Y.shape[1]),axis=1)-np.log(21)
  top=np.argmax(bf,axis=0);odds=np.sort(bf,axis=0);mx=odds[2]
  # Require odds against the sum of the other two, not just the runner-up
  margin=mx-np.logaddexp(odds[0],odds[1])
  for k in range(4):
   sl=slice(k*ntrial,(k+1)*ntrial)
   win=(top[sl]==k) if k!=3 else np.ones(ntrial,bool)
   alias=win&(margin[sl]>np.log(100))
   confirm=alias&(mx[sl]>np.log(150))
   out.append([label,err,K,gp,kind,j+1,k,ntrial,win.mean(),alias.mean(),confirm.mean(),(mx[sl]>np.log(150)).mean()])
 dfout=pd.DataFrame(out,columns='case sigma K gp strategy epochs truth trials top alias confirm detect'.split())
 dfout.to_csv(label+'.csv',index=False)
 return dfout
if __name__=='__main__':
 q,v,seeds=load()
 tasks=[('base',4,5,2,'optimal'),('best',3,5,2,'optimal'),('weak',4,3,2,'optimal'),('strong',4,7,2,'optimal'),('noisy',5,5,2,'optimal'),('gp4',4,5,4,'optimal'),('meridian',4,5,2,'meridian'),('random',4,5,2,'random'),('sine',4,5,2,'sine')]
 with mp.get_context('fork').Pool(3) as pool:out=pd.concat(pool.map(sims,tasks))
 out.to_csv('rates.csv',index=False)
