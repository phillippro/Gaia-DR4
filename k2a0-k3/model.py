import numpy as np
from scipy.optimize import least_squares
t,a,y,s,p=np.loadtxt('al.dat').T
u,v,sv=np.loadtxt('rv.dat').T
n=len(t);T=np.r_[t,u];tw=2*np.pi
sa,ca=np.sin(a),np.cos(a)
X=np.array([sa,ca,p,sa*t/365.25,ca*t/365.25,np.sin(3*a),np.cos(3*a),np.sin(5*a),np.cos(5*a)]).T
# Common broad flat linear parameters. Fixed distance scale only for converting photocentre into velocity.
def orbit(q):
 P,e,Tp,alpha,i,w,O=q.T[:,:,None]
 M=tw*((T-Tp)/P); E=M+.85*e*np.sign(np.sin(M))
 for _ in range(6):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 c=np.cos(E);h=np.sin(E);z=np.sqrt(1-e**2)
 W=np.cos(w);V=np.sin(w)
 x=(c[:,:n]-e);b=h[:,:n]*z
 al=alpha*((x*W-b*V)*(np.sin(O)*sa+np.cos(O)*ca)+(V*x+W*b)*np.cos(i)*(np.cos(O)*sa-np.sin(O)*ca))
 rv=tw*1731.45684*alpha/28.70274/P*np.sin(i)*(-h[:,n:]*V+z*c[:,n:]*W)/(1-e*c[:,n:])
 return np.c_[al,rv]
def model(q):
 z=orbit(q[:,0:7])+orbit(q[:,7:14])
 if q.shape[1]>16:z+=orbit(q[:,16:23])
 return z
def likelihood(q,detail=False):
 z=model(q);A=y-z[:,:n];R=v-z[:,n:]
 W=1/(s*s+np.exp(2*q[:,14,None]));U=1/(sv*sv+np.exp(2*q[:,15,None]))
 G=X.T@(W[:,:,None]*X)
 beta=np.linalg.solve(G,((W*A)@X)[:,:,None])[:,:,0]
 r=A-beta@X.T;gamma=(U*R).sum(1)/U.sum(1);d=R-gamma[:,None]
 if detail:return r,d,beta,gamma
 return .5*((np.log(W)-r*r*W).sum(1)+(np.log(U)-d*d*U).sum(1)-np.linalg.slogdet(G)[1]-np.log(U.sum(1)))
q0=np.array([710.15,.264,-350.,7.939,.079,-.096,.792,24.069,.173,-3.934,.995,.22,.144,2.89,-2.65,-1.8])
lo=np.array([650,.001,-480,5,.0001,-1.6,-1.,23.94,.001,-10,.5,.0001,-1.7,1.,-6,-6])
hi=np.array([780,.65,-220,11,.9,1.6,2.5,24.2,.65,3,1.5,1.1,2.,4.6,0,1.3])
def run(opt):
 def fun(x):
  r,d,*_=likelihood(x[None],True)
  return np.r_[r[0]/np.hypot(s,.07),d[0]/np.hypot(sv,.2)]
 return least_squares(fun,opt,bounds=(lo,hi),x_scale='jac',max_nfev=500)
if __name__=='__main__':
 for node in [0,1]:
  z=q0.copy();z[4]=(-1)**node*.08
  if node:lo[4]=-.9;hi[4]=-.0001
  o=run(z);print(o.cost,o.x);r,d,b,g=likelihood(o.x[None],True);print(np.std(r),np.std(d),b,g)
