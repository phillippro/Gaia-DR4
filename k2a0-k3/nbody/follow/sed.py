import numpy as np,pandas as pd,re
from scipy.stats import qmc
from scipy.special import logsumexp
obs=np.array([11.713886,10.782082,9.794787,8.550,7.894,7.742,7.610,7.569])
bands='BP G RP J H Ks W1 W2'.split()
seq=[]
for l in open('mam.txt'):
 if not re.match(r'^[KM][0-9]V\s',l) or len(l.split())<31:continue
 a=l.split()
 m,t,b,r,g,jh,hk,k,w=map(lambda i:float(a[i]),[30,1,11,12,13,19,20,22,23])
 seq.append([m,t,g-r+b,g,g-r,k+hk+jh,k+hk,k,k-w,float(a[24]) if a[24]!='...' else np.nan])
s=np.array(seq[::-1]);ok=np.isfinite(s[:,-1]);s[:,-1]=s[:,-2]-np.interp(s[:,0],s[ok,0],s[ok,-1])
A=np.array([1.07,.8,.63,.28,.18,.11,.06,.05])
def run(n,prior='flat',scale=1):
 u=qmc.Sobol(n+1,scramble=True,seed=818).random_base2(18)
 m=.079+.801*u[:,:n] if prior=='flat' else .079*(.88/.079)**u[:,:n]
 m.sort(axis=1);m=m[:,::-1]
 av=u[:,-1]*.10
 flux=np.array([10**(-.4*np.interp(m,s[:,0],c)) for c in s[:,2:].T])
 total=flux.sum(axis=2)
 mod=-2.5*np.log10(total.T)+5*np.log10(100/28.70274)+av[:,None]*A
 res=mod-obs
 # analytically integrate shared grey and colour errors
 cov=np.diag(np.array([.01,.01,.01,.026,.021,.023,.031,.021])**2+scale**2*np.array([.065,.035,.04,.045,.045,.04,.08,.115])**2)
 cov+=scale**2*(.15**2+.10**2*np.outer(A,A))
 ll=-.5*((res@np.linalg.inv(cov))*res).sum(axis=1)
 w=np.exp(ll-logsumexp(ll));print(n,prior,scale,'effective',round(1/(w@w)),'ln avg L',round(logsumexp(ll)-np.log(len(ll)),3),'min chi2',round(-2*ll.max(),3))
 ix=np.random.default_rng(58).choice(len(w),30000,p=w)
 df=pd.DataFrame(m[ix],columns=list('ACBD')[:n])
 for i,b in enumerate(bands):df[b]=mod[ix,i]
 if n==4:
  for j,b in [(1,'G'),(4,'H')]:
   f=flux[j,ix]/total[j,ix,None]
   df['CD'+b]=f[:,1]+f[:,3]
   df['swap'+b]=f[:,2]+f[:,3]
   df['Cpair'+b]=f[:,1]/(f[:,0]+f[:,1])
  print(df[['A','C','B','D','CDG','CDH','swapG']].quantile([.16,.5,.84]).round(4))
  print('P in window',df.CDG.between(.104,.153).mean(),'conditional H',df[df.CDG.between(.104,.153)].CpairH.quantile([.16,.5,.84]).values)
  if scale==1 and prior=='flat':df.to_csv('draws.csv',index=False)
 print('median residual',np.round(df[bands].median().values-obs,3))
if __name__=='__main__':
 for n in range(1,5):run(n)
 run(4,'log');run(4,scale=1.7)
