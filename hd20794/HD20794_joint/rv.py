import numpy as np
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import minimize,least_squares
from astropy.timeseries import LombScargle
def read(k):
 return np.array([[float(x) for x in l.split()[:3]] for l in open(k+'.tsv') if l.strip() and l.strip()[0].isdigit()])
def data(red=.45,split=False):
 rows=[]
 for j,k in enumerate(['harps03','harps15','espsbart']):
  t,y,s=read(k).T
  if j==2:
   t-=2400000;y=(y-87.83)*1000-1.43*(t-58721)/365.25
  for n in np.unique(np.floor(t)):
   h=np.floor(t)==n
   if j==2 and n<58721:continue
   w=1/s[h]**2
   rows.append([t[h].mean(),np.average(y[h],weights=w),w.sum()**-.5,j+int(split and n>=59700 and j==2)])
 t,y,s,j=np.array(rows).T
 h=(abs(y-np.array([np.median(y[j==z]) for z in j]))<5)&(s<1)
 t,y,s,j=[z[h] for z in [t,y,s,j]]
 print('RV',np.unique(j,return_counts=True),np.std(y[j==2]))
 C=np.diag(s*s+np.choose(j.astype(int),[1.03,.96,.60,.60])**2)+red**2*np.exp(-abs(t[:,None]-t)/25)
 L=cholesky(C,lower=True)
 X=np.column_stack([j==v for v in np.unique(j)]+[f(2*np.pi*t/p) for p in [18.3142,89.68] for f in (np.sin,np.cos)])
 W=solve_triangular(L,np.eye(len(t)),lower=True)
 U=np.linalg.qr(W@X)[0]
 W=W-U@(U.T@W)
 return t,y,W,X
def orbit(t,p,e,w,m):
 M=2*np.pi*(t-57500)/p+m
 E=M+e*np.sin(M)
 for _ in range(6): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 a=np.cos(E)-e;b=np.sqrt(1-e*e)*np.sin(E)
 return (a*np.cos(w)-b*np.sin(w)),(a*np.sin(w)+b*np.cos(w)),((a*np.cos(w)-b*np.sin(w))/(1-e*np.cos(E))+e*np.cos(w))
def fit(t,y,W):
 Y=W@y
 def fun(z):return Y-W@(z[0]*orbit(t,*z[1:])[2])
 fits=[least_squares(fun,[.5,647.6,.35,w,m],bounds=([0,620,0,-20,-20],[2,680,.85,20,20])) for w in [-2,0,2] for m in [-2,0,2]]
 f=min(fits,key=lambda f:f.cost)
 print(f.x, Y@Y-2*f.cost,2*f.cost/len(t))
 return f.x
if __name__=='__main__':
 for red,split in [(.45,False),(0,False),(.6,True)]:
  t,y,W,X=data(red,split);z=fit(t,y,W)
  np.savetxt('start'+str(red),z)
