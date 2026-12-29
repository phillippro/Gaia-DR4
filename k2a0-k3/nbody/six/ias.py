from model import *
import rebound
def run(k,x):
 M=Model(k);m=M.masses(x);N=M.N
 p=x[M.O:].reshape(-1,6)
 def pair(u,v,i):
  b=m[u].sum();c=m[v].sum()
  P,e,ma,I,w,l=p[i];O=l-w
  # REBOUND osculating Keplerian initial conditions
  r=rebound.Simulation();r.G=.0002959122082855911
  r.add(m=c);r.add(m=b,P=P,e=e,M=ma,inc=I,omega=w,Omega=O)
  y=r.particles[1];z=np.array(y.xyz+y.vxyz)
  state[u]+=z*c/(b+c);state[v]-=z*b/(b+c)
  return u+v
 state=np.zeros((N,6));a=[0];c=[2]
 if k in (32,33):a=pair(a,[4],3)
 if k==23:c=pair(c,[4],3)
 if k==33:c=pair(c,[5],4)
 a=pair(a,[1],1)
 if k==31:a=pair(a,[3],2)
 elif k!=3:c=pair(c,[3],2)
 pair(a,c,0)
 out=np.zeros((len(ts),N,3))
 for sign in [1,-1]:
  s=rebound.Simulation();s.G=.0002959122082855911;s.integrator='ias15'
  for mass,(xx,y0,z0,vx,vy,vz) in zip(m,state):s.add(m=mass,x=xx,y=y0,z=z0,vx=vx,vy=vy,vz=vz)
  for j in np.where(sign*ts>=0)[0][::sign]:
   s.integrate(ts[j])
   out[j]=[[b.x,b.y,b.vz*1731.4568368] for b in s.particles]
 ref=out[back]
 for den in [1,2,4]:
  h=M.h/den;v=M.evaluate(x,h=h,detail=True)
  if v is None:continue
  d=M.sim(x,h=h)-ref
  al=28699*(sa*(d[:n,:,1]@v[4])+ca*(d[:n,:,0]@v[4]))
  print(k,h,np.sqrt(np.mean(al**2)),np.sqrt(np.mean(d[n:,0,2]**2)),flush=True)
if __name__=='__main__':
 for k in modes:
  run(k,np.load('coplanar.npy') if k==32 else np.load('chain23_1.npy')[3500,:-1].copy() if k==23 else np.load('init%d.npz'%k)['x'])
