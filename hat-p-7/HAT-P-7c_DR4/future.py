from model import *
def vel(q,t):
 lp,lm,e,M,w,ci,o=q
 p=np.exp(lp);m=np.exp(lm)/1047.35
 a=m*(p/(1.5+m))**(2/3)
 n=2*np.pi/p;L=M+n*(np.asarray(t)-2017.5);E=L+e*np.sin(L)
 for k in range(10):E-=(E-e*np.sin(E)-L)/(1-e*np.cos(E))
 return 4740.47*a*n*np.sqrt(1-ci**2)*(np.sqrt(1-e*e)*np.cos(E)*np.cos(w)-np.sin(E)*np.sin(w))/(1-e*np.cos(E))
if __name__=='__main__':
 a=np.loadtxt('main.txt')
 for r in a:
  if r[0]==-1 or (r[0]==1 and r[1] in [40,50,70,120,150,200,300,490]):
   q=r[3:];v=vel(q,[2017.5,2026.5,2027.5,2028.5]);print(show(r[2:]),(v-v[0]).round(),round(v[-1]-v[-2],1))
