from summary import *
bjd,berv,h,y,err=np.loadtxt('night.csv',delimiter=',',skiprows=1).T
a=load('base');w,m,i,p,e,s,ms,M,om,o,star,_=a
n=2*np.pi/p
def f(t):
 L=M+n*((t-2451545)/365.25-17.5);E=L+.85*e*np.sign(np.sin(L))
 for k in range(12):E-=(E-e*np.sin(E)-L)/(1-e*np.cos(E))
 return 4740.47*s*ms/(1047.35*star+m)*n*(np.sqrt(1-e*e)*np.cos(E)*np.cos(om)-np.sin(E)*np.sin(om))/(1-e*np.cos(E))
v=np.array([f(t)+214*h0 for t,h0 in zip(bjd,h)])
for tag,yy in [('green',y),('red',[-281,0,-21]),('broad',y)]:
 u=v-np.array(yy)[:,None];r=u-np.average(u,axis=0,weights=err**-2)
 b=a.copy();b[0]*=np.exp(-.5*np.sum((r/err[:,None])**2,axis=0)/(4 if tag=='broad' else 1))
 z,q=calc(b);print(tag,z[0],z[1],q)
