import numpy as np
a=np.loadtxt('al.txt');t=a[:,0];X=a[:,1:7];y=a[:,7]
def k(d):return np.exp(-.5*((t[:,None]-t)/d)**2)
A=np.diag(a[:,-1]**2+.06**2)
B=A+.04**2*k(2)
for name,C in [('ind',A),('corr',B),('strong',B+.065**2*k(6)),('slow',B+.04**2*k(100))]:
 W=np.linalg.inv(C);F=X.T@W@X
 r=y-X@np.linalg.solve(F,X.T@W@y)
 l=-.5*(r@W@r+np.linalg.slogdet(C)[1]+np.linalg.slogdet(F)[1])
 d=np.load('new'+name+'31.npz')
 print(name,'null',l,'planet',l+d['logZ'],'null chi2',r@W@r,'N',len(t))
print(t.min(),t.max())
