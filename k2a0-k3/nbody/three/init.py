from search import *
from pull import ids
for i,s in enumerate(ids.split(',')):
 r=cat.loc[int(s)];t,a,y,se,p=np.loadtxt(f'al{i}').T;u,v,w=np.loadtxt(f'rv{i}').T
 X=np.array([np.sin(a),np.cos(a),p,t*np.sin(a)/365,t*np.cos(a)/365]).T
 P=[r.period,r.period2];e=[r.eccentricity,r.eccentricity2];T=[r.t_periastron,r.t_periastron2]
 X=np.c_[X,orbit(t,a,P[0],e[0],T[0]),orbit(t,a,P[1],e[1],T[1])]
 z=np.linalg.lstsq(X,y,rcond=None)[0][5:].reshape(2,2,2)
 L=[];V=[]
 for j,h in enumerate(z):
  B=h.T[::-1];A,S,D=np.linalg.svd(B)
  if np.linalg.det(A)<0:A[:,1]*=-1;S[1]*=-1
  if np.linalg.det(D)<0:D[1]*=-1;S[1]*=-1
  o=np.arctan2(A[1,0],A[0,0]);b=np.arctan2(D[1,0],D[0,0]);inc=np.arccos(S[1]/S[0]);M=-2*np.pi*T[j]/P[j]
  L.append([P[j],e[j],M,inc,b,b+o])
  def height(t):
   x,_,q,_=orbit(t,np.full(len(t),np.pi/2),P[j],e[j],T[j]).T
   return (x*np.sin(b)+q*np.cos(b))*np.sin(inc)*S[0]/r.parallax
  V.append((height(u+.001)-height(u-.001))*1731.46/.002)
 k=np.linalg.lstsq(np.c_[np.ones(len(u)),np.array(V).T]/w[:,None],v/w,rcond=None)[0];print(i,k)
 for j in range(2):
  if k[j+1]<0:L[j][4]+=np.pi
 np.savetxt(f'p{i}',L)
