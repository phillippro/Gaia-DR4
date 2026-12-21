from model import *
import model as m
a=np.loadtxt('main.txt');q=a[0,3:]
setup(exact=True)
v,al,y=orbit(q)
for k in range(4):
 u=ra(v)[j==k]; print(k,np.std(u),np.median(sr[j==k]))
print('timing',np.where(abs(ta(y))>4),t[abs(ta(y))>4])
for k in range(3):
 setup(exact=True)
 if k==0:
  m.ta=project(B[:,:2],dt,np.where(abs(ta(y))>4,1e6,s))
 if k==1:
  m.ra=project(R[:,:5],rv,np.hypot(sr,np.array([6,12,12,45])[j]))
 if k==2:
  m.ta=lambda x:x*0
 b=min([opt(z[3:]) for z in a[:6]],key=lambda r:r[0])
 print(k,show(b),flush=True)
