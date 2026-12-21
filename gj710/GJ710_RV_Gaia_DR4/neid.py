import numpy as np
d=np.loadtxt('GJ710_NEID.dat',skiprows=1)
t0,v0,e0=d.T
print('NEID centered RMS without jitter weighting',np.std(v0))
for row in np.loadtxt('noNEID/results.csv',delimiter=',',skiprows=1):
 if row[0]==1:
  l=2*np.pi*(t0-2458700)/row[1]
  print(row[1],np.std(v0-row[-2]*np.cos(l)-row[-1]*np.sin(l)))
exec(open('fit.py').read().split('periods=')[0].replace('for j in range(2):','for k,j in enumerate([0,1,5]):').replace('h[6+j]','h[6+k]').replace('[3,2,np.log','[3,2,2,np.log').replace('[(0,40)]*2+','[(0,40)]*3+'))
z=rv(0,True)[0]
for P in [36.8,123,191,202,650]:
 a,q,c,h=rv(P,True)
 print('NEID OU',P,np.linalg.norm(q[-2:]),z-a-2*np.log(len(V)),joint(P,q[-2:],c[-2:,-2:])[0])
