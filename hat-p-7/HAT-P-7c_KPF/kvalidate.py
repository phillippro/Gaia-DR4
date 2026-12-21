from kbayes import *
from model import project
def check(p):
 lp,e,M,ci,o=p
 n=2*np.pi/np.exp(lp);L=M+n*times;E=L+.85*e*np.sign(np.sin(L))
 for k in range(12):E-=(E-e*np.sin(E)-L)/(1-e*np.cos(E))
 C=np.cos(E);S=np.sin(E);b=np.sqrt(1-e*e);si=np.sqrt(1-ci*ci)
 c,x,w,*_=stats(p)
 X=((C-e)*x-b*S*w);Y=((C-e)*w+b*S*x)
 v=4740.47*n*(b*C*x-S*w)/(1-e*C)
 ind=rows[:,0].astype(int);i=ind[len(rv):len(rv)+len(g)]
 al=2.975*((east*np.sin(o)+north*np.cos(o))*X[i]+ci*(east*np.cos(o)-north*np.sin(o))*Y[i])/si
 delay=499.005*Y[ind[-len(dt):]]
 u=[project(H,y,err)(val) for H,y,err,val in [(R,rv,rerr,v[:len(rv)]),(G,g,sg,al),(B,dt,s,delay)]]
 return c,sum(a@a for a in u),u
if __name__=='__main__':
 for i in range(5):
  p=prior(np.random.rand(5));print(check(p)[:2])
