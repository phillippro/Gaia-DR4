from model import *
from multiprocessing import Pool
def effect(job):
 k,j,i=job;M=Model(k);x=np.load('chain%d_%d.npy'%(k,j))[i,:-1].copy()
 m=M.masses(x);a=M.evaluate(x,detail=True);b=M.evaluate(x,h=M.h/2,detail=True)
 if b is None:b=a;delta=-1e9
 else:delta=b[0]-a[0]
 val,ll,norm,plx,fg,fh,R=b
 # residual power in full-model prediction
 W=2*pi/3.896
 U=np.array([np.cos(W*t),np.sin(W*t)]).T
 L=np.c_[U*sa[:,None],U*ca[:,None]]
 S=np.c_[np.cos(W*tr),np.sin(W*tr),np.ones(len(tr))]
 power=0.
 for H,r,err in [(L,R[0],np.hypot(se,np.exp(x[M.N+2]))),(S,R[1],np.hypot(er,np.exp(x[M.N+3])))]:
  power+=np.linalg.norm(np.linalg.qr(H/err[:,None])[0].T@r)**2
 alpha=K=0
 if M.N>=5:
  f=M.sim(x,h=M.h/2 if delta>-1e8 else M.h)
  h=0 if k!=23 else 2
  wr=m[4]/(m[h]+m[4])
  vec=f[:,h]-f[:,4]
  dAL=(vec[:n,0]*ca+vec[:n,1]*sa)*plx*1000*(fg[h]*wr-fg[4]*(1-wr))
  alpha=np.linalg.norm(np.linalg.lstsq(L,dAL,rcond=None)[0].reshape(2,2),2)
  if h==0:K=np.linalg.norm(np.linalg.lstsq(S,vec[n:-4,2]*wr,rcond=None)[0][:2])
 return [k,j,i,val,delta,plx,fg[2]+(fg[3] if k not in (3,31) else 0)+(fg[4] if k==23 else fg[5] if k==33 else 0),fg[1],*list(-2*ll[:5]),power,alpha,K]
if __name__=='__main__':
 jobs=[(k,j,i) for k in modes for j in range(4 if modes[k]>=5 else 3) for i in np.linspace(5000 if k==3 else 3000,9999 if k==3 else 5999,30,dtype=int)]
 with Pool(4) as p:
  for row in p.imap(effect,jobs):print(*row,flush=True)
