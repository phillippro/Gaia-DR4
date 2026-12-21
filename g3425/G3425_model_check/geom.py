from base import *
from scipy.linalg import solve_triangular
from scipy.optimize._numdiff import approx_derivative
from scipy.optimize import OptimizeResult
from scipy.stats import chi2
cfjd=cf.bjd.to_numpy()
iv=np.r_[inst,[3]*4];rv=np.r_[vr,cf.rv]
idx=np.argsort(ta);group=np.zeros(len(ta),int);group[idx]=np.cumsum(np.r_[False,np.diff(ta[idx])>1])
print('No visits',group.max()+1,'dy',np.quantile(dy,[.16,.5,.84]),'N',len(pd.read_csv('cal.csv')))
def fit(jcf=.2,jrv=0.01,jgroup=0,mult=1,skip=-1,noCF=False):
 mask=(group!=skip);mm=np.arange(len(rv))<len(rv)-(4 if noCF else 0)
 rr=np.hypot(dv,jrv);errs=np.r_[rr,np.hypot(cf.formal,jcf)][mm]
 cov=np.diag((dy*mult)**2)+jgroup**2*(group[:,None]==group[None,:])
 L=np.linalg.inv(np.linalg.cholesky(cov[mask,:][:,mask]))
 D=np.eye(4)[iv[mm],:3 if noCF else 4]/errs[:,None]
 Q=np.linalg.qr(D)[0];QV=(np.eye(len(D))-Q@Q.T)/errs
 Xw=L@X[mask];Q=np.linalg.qr(Xw)[0];MX=(np.eye(len(L))-Q@Q.T)@L
 def res(p):
  w,v,a=orbit(p);raw,alpha=p[7:]
  return np.r_[MX@(y-pf*raw-w*alpha)[mask],QV@(rv-v)[mm]]
 def calc(p):
  P,K,e,o,l,i,N,raw,alpha=p
  a=orbit(p)[2]; fm=(a*np.sin(i))**3/(P/365.25)**2;H=fm/np.sin(i)**3
  return np.r_[P,K,e,i*180/np.pi,raw,alpha,a,alpha/a,raw-alpha/a,fm,H]
 fit=least_squares(res,[879.34,22.83,.055,1.66,1.4216,1.3923,4.7663,.624,1.047],x_scale='jac',ftol=1e-12)
 cov=np.linalg.inv(fit.jac.T@fit.jac);J=approx_derivative(calc,fit.x)
 prop=J@cov@J.T;q=calc(fit.x);sigq=np.sqrt(np.diag(prop))
 if skip<0:
  print('case',jcf,jrv,jgroup,mult,noCF,'chi2',np.round([sum(fit.fun[:len(L)]**2),sum(fit.fun[len(L):]**2)],3), 'corr alpha_pi',round(prop[4,5]/sigq[4]/sigq[5],3))
  print(q.round(5)); print(sigq.round(5))
  if mult==1 and jgroup==0 and jcf==.2 and jrv==.01 and not noCF:
   np.savez('orbit.npz',p=fit.x,cov=cov,q=q,prop=prop)
   print('residuals',fit.fun[len(L):])
 return [q[8],sigq[8],q[4],q[5],q[6],q[-1],q[1]]
if __name__=='__main__':
 tests=[{},dict(noCF=True),dict(jgroup=.03),dict(jgroup=.05),dict(mult=1.25),dict(mult=1.25,jgroup=.05,jrv=.25,jcf=.5),dict(jcf=.1),dict(jcf=.5),dict(jrv=.25),dict(jrv=.5)]
 cols='z zerr pi alpha a1 H K'.split()
 df=pd.DataFrame([fit(**t) for t in tests],columns=cols);df.insert(0,'test',[str(t) for t in tests]);df.to_csv('geom.csv',index=False)
 jk=pd.DataFrame([fit(skip=j) for j in range(group.max()+1)],columns=cols);jk.to_csv('jk.csv',index=False)
 print(jk.describe().round(4));print('jk std',jk.z.std()*(len(jk)-1)/len(jk)**.5)
