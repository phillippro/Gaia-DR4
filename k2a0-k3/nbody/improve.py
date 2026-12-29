from infer import *
# Joint proposals in amplitude-adapted coordinates retain physical target density.
# Condition F_B,F_C on two photocentre scales with exact triangular Jacobian.
def coords(x,mode,reverse=False):
 z=x.copy()
 ma,mb,mc=x[:3];md=0 if mode==3 else x[20];fd=0 if mode==3 else np.exp(x[21])
 ab=ma+mb;cd=mc+md
 kb=(ab*(x[11]/365.2569)**2)**(1/3)
 kw=((ab+cd)*(x[5]/365.2569)**2)**(1/3)
 if not reverse:
  fb,fc=np.exp(x[3:5]);den=1+fb+fc+fd
  z[3]=kb*((1+fb)*mb/ab-fb)/den
  z[4]=kw*(cd/(ab+cd)-(fc+fd)/den)
  return z
 C=cd/(ab+cd)-x[4]/kw;F=mb/ab-x[3]/(kb*(1-C))
 if not (0<C<1 and 0<F<1):return None,-np.inf
 fb=F/(1-F);fc=C*(1+fb)/(1-C)-fd
 if fc<=0:return None,-np.inf
 z[3:5]=np.log([fb,fc])
 jac=np.log((1+fb)**3/(kb*kw*fb*fc*(1-C)**3))
 return z,jac
def run(mode,i,N=18000):
 rng=np.random.default_rng(mode*101+i)
 old=np.load(f'run{mode}_{i}.npy')
 x=old[old[:,-1].argmax(),:-1];z=coords(x,mode)
 def f(z):
  x,j=coords(z,mode,True)
  if x is None:return -np.inf,None
  return score(x,mode)+j,x
 lp,x=f(z)
 def res(z):
  x,j=coords(z,mode,True)
  q=decode(x);return np.r_[calc(q,mode,jfix=[.063,.55,.13]),pri(q,mode)]
 J=approx_derivative(res,z,method='2-point')
 sig=np.array([.05,.035,.04,.003,.003,2,.015,3,.08,.8,.06,.03,.08,1,.05,.4,.08,.085,.19,.6,.04,1,.45,.32,6,.8,1.,1.])[:len(x)]
 C=np.linalg.inv(J.T@J+np.diag(sig**-2))
 idx=[np.arange(len(x)),np.arange(17),np.arange(17,20),np.array([0,1,2,3,4])]
 if mode==22:idx+=[np.arange(20,28),np.arange(22,28),np.array([0,1,2,3,4,20,21])]
 def decomp(C):
  P=np.linalg.inv(C)
  return [np.linalg.cholesky(np.linalg.inv(P[np.ix_(j,j)]))*(2.38/np.sqrt(len(j))) for j in idx]
 L=decomp(C);scale=np.ones(len(idx))*.6
 acc=0;out=[];states=[]
 for it in range(N):
  b=rng.integers(len(idx));jj=idx[b]
  new=z.copy();new[jj]+=scale[b]*(L[b]@rng.normal(size=len(jj)))
  p,a=f(new)
  ok=np.log(rng.uniform())<p-lp
  if ok:z=new;lp=p;x=a;acc+=1
  if it<N//3:scale[b]=np.clip(scale[b]*np.exp(.05*(ok-.245)),.02,3)
  states.append(z);out.append(np.r_[x,lp-coords(z,mode,True)[1]])
  if it in (1999,3999,5999):
   L=decomp(.25*C+.75*np.cov(np.array(states).T))
  if (it+1)%3000==0:
   print(mode,i,it+1,lp,acc/(it+1),flush=True)
   np.save(f'better{mode}_{i}.npy',out)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
