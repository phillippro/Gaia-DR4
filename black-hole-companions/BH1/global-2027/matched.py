import os
os.chdir('dense')
from design27 import *
from scipy.special import logsumexp
def shape(q,v,ix):
 P=q[:,1];e=q[:,2];inc=q[:,4]
 ax=(P/365.25)**(2/3)*mass/(M+mass)**(2/3)
 k=2*pi*1731.45684*ax*np.sin(inc)/P/np.sqrt(1-e*e)
 return v[:,n:][:,ix]/k[:,None]
def run(label,err=4,K=5,gp=2,trials=384):
 ix=pd.read_csv('rank.csv').slot.values
 L=np.linalg.cholesky(cov(err,gp)[np.ix_(ix,ix)])
 rng=np.random.default_rng(27009)
 q,v,_=load();sel=[]
 for j in range(3):
  mask=(q[:,0]==j)&np.isfinite(v[:,0])&(abs(np.cos(q[:,4]))<.95)
  sel.extend(rng.choice(np.flatnonzero(mask),trials,replace=False))
 y=np.vstack([shape(q[sel],v[sel],ix)*K,np.zeros((trials,len(ix)))])
 d=np.load('templates.npz');x=shape(d['q'],d['v'],ix)
 # Signed amplitude with Gaussian scale 5 m/s. Integrate offset by innovations.
 B=solve_triangular(L,np.c_[np.ones(len(ix)),x.T,y.T],lower=True)
 B[:,-len(y):]+=rng.normal(size=(len(ix),len(y)))
 t=B[:,0];s=np.cumsum(t*t);a=B[:,1:]
 A=(a[1:]-t[1:,None]*np.cumsum(t[:,None]*a,axis=0)[:-1]/s[:-1,None])*np.sqrt(s[:-1]/s[1:])[:,None]
 X=A[:,:len(x)];Y=A[:,len(x):]
 cuts=np.cumsum(np.bincount(d['q'][:,0].astype(int)))[:-1]
 out=[];H=np.zeros((len(x),len(y)));p0=0
 for count in range(5,211,5):
  u=count-1;H+=X[p0:u].T@Y[p0:u];p0=u
  g=(X[:u]**2).sum(0)[:,None]+.04
  logl=.5*(H**2/g-np.log(g*25))
  b=np.stack([logsumexp(b,axis=0)-np.log(len(b)) for b in np.split(logl,cuts)])
  top=b.argmax(0);a,b1,mx=np.sort(b,axis=0)
  good=mx-np.logaddexp(a,b1)>np.log(100)
  for j in range(4):
   sl=slice(j*trials,(j+1)*trials)
   hit=good[sl]&((top[sl]==j)|(j==3));detect=mx[sl]>np.log(150)
   out.append([label,count,j,trials,hit.mean(),(hit&detect).mean(),((~(top[sl]==j))&good[sl]&detect).mean()])
 r=pd.DataFrame(out,columns='case epochs truth trials alias confirm wrong'.split())
 r.to_csv('match_'+label+'.csv',index=False)
 print(label,flush=True)
 for j,h in r.groupby('truth'):
  print(j,*[h.epochs[np.minimum.accumulate(h[c].values[::-1])[::-1]>=.9].min() for c in ['alias','confirm']],h.iloc[-1].values,flush=True)
if __name__=='__main__':
 import multiprocessing as mp
 with mp.get_context('fork').Pool(3) as pool:pool.starmap(run,[('base',4),('best',3),('weak',4,3),('noisy',5),('strong',4,7),('gp4',4,5,4),('historical',5.5,4.5)])
