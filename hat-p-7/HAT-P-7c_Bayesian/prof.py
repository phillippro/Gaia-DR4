from validate import *
from scipy.optimize import minimize
def objective(z,m):
 p=np.ascontiguousarray(z,dtype=float)
 lp,e,M,ci,o,w=p
 rho=(m/1047.35)*(np.exp(lp)/(1.51+m/1047.35))**(2/3)*np.sqrt(1-ci**2)
 x=rho*np.cos(w);y=rho*np.sin(w)
 fn(p.ctypes.data,*args)
 aa,ab,bb,ay,by=out
 return chi0+aa*x*x+2*ab*x*y+bb*y*y-2*x*ay-2*y*by
a=np.load('base1.npy').real
u=np.loadtxt('main.txt')
last=[]
for m in [500,300,200,150,120,100,87.4,80,70,60,50,40,30,13]:
 l=a[np.argsort(a[:,-1]+((a[:,1]/m-1)*40)**2)[:200:40]]
 starts=[[np.log(r[3]),r[4],r[7],np.cos(np.radians(r[2])),r[9],r[8]] for r in l]+last+[r[[3,5,6,8,9,7]] for r in u if r[1]==m or r[0]==-1]
 r=min([minimize(objective,q,args=(m,),method='L-BFGS-B',bounds=[(np.log(8),np.log(1000)),(0,.95),(None,None),(-.99999,.99999),(None,None),(None,None)],options=dict(ftol=1e-11,maxiter=500)) for q in starts],key=lambda b:b.fun)
 last=[r.x];print(m,r.fun,*r.x,flush=True)
