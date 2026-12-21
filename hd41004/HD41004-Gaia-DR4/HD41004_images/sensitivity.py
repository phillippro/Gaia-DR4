from psf import *
d=np.genfromtxt('matched2D.csv',delimiter=',',skip_header=1)[:,1:]
I=[r['transit_id'] for r in csv.DictReader(open('matched2D.csv'))]
def positions(q):
 pos=u*0
 for m in [6,12]:
  mask,pp,Z,M=fit2(m,q);pos[mask]=pp
 return pos
one=positions(0)
Y=[]
for q in [.035,.045,.054,.065,.075]:
 val=u+positions(q)-one
 Y.append([np.median(val[(ids==i)&(used==1)]) for i in I])
Y=np.array(Y).T
for harm in (True,False):
 P,R0,R1=solve(*d[:,:4].T,Y,harm)
 if harm:np.savetxt('sensitivity.csv',np.c_[grid,P],delimiter=',',header='period_days,q035,q045,q054,q065,q075',comments='')
T,H,P,C=d[:,:4].T; S,D=np.sin(H),np.cos(H)
X=np.c_[S,D,P,T*S,T*D,C,S*T*T,D*T*T,np.sin(3*H),np.cos(3*H)]
M=2*np.pi*T[None,:]*365.25/963+np.arange(180)[:,None]*np.pi/90
E=M.copy()
for _ in range(12):E-=(E-.74*np.sin(E)-M)/(1-.74*np.cos(E))
x=np.cos(E)-.74;z=np.sqrt(1-.74**2)*np.sin(E)
U=np.stack([S*x,S*z,D*x,D*z],axis=2)
Q=np.eye(len(T))-X@np.linalg.pinv(X)
B=np.linalg.pinv(Q@U)@(Q@Y);ii=np.argmin(np.sum((Q@Y-Q@U@B)**2,axis=1),axis=0)
print('alpha mas',np.linalg.svd(B[ii,:,np.arange(5)].reshape(5,2,2),compute_uv=False)[:,0])
