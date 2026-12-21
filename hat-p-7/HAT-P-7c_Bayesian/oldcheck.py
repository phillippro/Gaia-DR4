from validate import *
r=np.loadtxt('main.txt')[0,3:];lp,lm,e,M,w,ci,o=r;p=np.array([lp,e,M,ci,o]);fn(p.ctypes.data,*args)
m=np.exp(lm)/1047.35;rho=m*(np.exp(lp)/(1.50+m))**(2/3)*np.sqrt(1-ci**2)
x=rho*np.cos(w);y=rho*np.sin(w)
aa,ab,bb,ay,by=out
print(chi0+aa*x*x+2*ab*x*y+bb*y*y-2*x*ay-2*y*by)
