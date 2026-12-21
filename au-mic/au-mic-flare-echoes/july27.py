from flare import *
s,dt,t,F,S,tr,y,n,L=load(glob.glob('tess2025*fits')[0])
x=(t-3883.9444083506464)*1440
m=(x>-50)&(x<36)&((x<-3)|(x>2))
D=[(x[m],F[m]/np.median(F[m&(x<-3)])-1,n)]
for c,e in [('ep04',.003),('ep02',.0045)]:
 p=pd.read_csv('phot.csv');p=p[(p.camera==c)&(p['min']<36)]
 a=(p['0b']/p['1b']).values;x=p['min'].values;D.append((x,a/np.median(a[x<-3])-1,e))
for k in [1,3]:
 def fit(z):
  out=[];chi=0
  for x,a,e in D[:k]:
   A=np.c_[np.ones(len(x)),x/60,(x>0)*np.exp(-np.maximum(x-2,0)/z)]
   b=np.linalg.lstsq(A,a,rcond=None)[0];chi+=np.sum(((a-A@b)/e)**2)
   out.append([len(x),b[-1],np.sqrt(np.linalg.inv(A.T@A)[-1,-1])*e])
  return chi,z,out
 print(min(map(fit,np.arange(2,60.1,.25))))
