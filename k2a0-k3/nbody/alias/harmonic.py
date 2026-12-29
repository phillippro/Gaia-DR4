from base import *
from multiprocessing import Pool
def work(job):
 k,j,hs=job
 M,x=state(k,j);M.h/=2
 old=X.copy()
 ext=np.column_stack([f(i*ang) for i in hs for f in [np.sin,np.cos]]) if hs else np.empty((n,0))
 M.evaluate.__func__.__globals__['X']=np.c_[old[:,:9],ext]
 # freeze jitters in optimization for a common metric, keep physical B,C magnitude penalty
 idx=np.delete(np.arange(len(x)),np.arange(M.N+2,M.N+5))
 def res(q):
  z=x.copy();z[idx]=q
  return M.evaluate(z,fit=True)
 opt=least_squares(res,x[idx],bounds=(M.lo[idx],M.hi[idx]),max_nfev=160,ftol=1e-7,x_scale='jac')
 x[idx]=opt.x;R=res(x[idx]);m=M.masses(x);f=M.evaluate(x,detail=True)[4]
 CD=f[2:].sum()
 a=28699*CD*abs(m[3]/m[2:].sum()-f[3]/CD)*(m[2:].sum()*(x[-6]/365.2569)**2)**(1/3) if k==22 else 0
 out=[k,j,'_'.join(map(str,hs)) if hs else 'base',opt.nfev,R@R,R[:n]@R[:n],R[n:n+68]@R[n:n+68],x[-6],a,CD,x[0]]
 print(*out,flush=True)
 return out
if __name__=='__main__':
 with Pool(6) as pool:
  ans=pool.map(work,[(k,j,h) for h in [[],[4],[4,6],[2,4,6,7]] for k in [3,22] for j in range(3)],chunksize=1)
 pd.DataFrame(ans,columns='model chain harm neval chi AL RV P amplitude share mA'.split()).to_csv('refit.csv',index=False)
