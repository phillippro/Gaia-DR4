from infer import *
import rebound
from multiprocessing import Pool
cart=fn.__self__ if hasattr(fn,'__self__') else None
cart=ct.CDLL('./orbit.so').cart
cart.argtypes=[ct.c_int,ar,ar];cart.restype=None
def build(k,q):
 s=rebound.Simulation();s.G=.0002959122082855911
 z=np.zeros((3 if k==3 else 4,7));cart(k,q,z)
 for m,x,y,z0,vx,vy,vz in z:s.add(m=m,x=x,y=y,z=z0,vx=vx,vy=vy,vz=vz)
 return s
def axes(s,k):
 p=s.particles
 def cm(ids):
  m=sum(p[i].m for i in ids)
  return [m]+[sum(getattr(p[i],name)*p[i].m for i in ids)/m for name in ['x','y','z','vx','vy','vz']]
 def pair(i,j):
  u,v=cm(i),cm(j);r=np.array(u[1:])-v[1:]
  return 1/(2/np.linalg.norm(r[:3])-r[3:]@r[3:]/(s.G*(u[0]+v[0])))
 return np.array([pair([0],[1])]+([pair([0,1],[2])] if k==3 else [pair([2],[3]),pair([0,1],[2,3])] if k==22 else [pair([0,1],[3]),pair([0,1,3],[2])]))
def test(row):
 k,i,j,q=row
 s=build(k,q);s.exit_min_distance=.005;s.exit_max_distance=10;en=s.energy();a0=axes(s,k)
 stat='pass';dr=0
 try:
  for T in np.arange(.1,100.01,.1):
   s.integrate(T*365.25)
   a=axes(s,k);dr=max(dr,max(abs(a/a0-1)))
   if min(a)<=0 or dr>.5:stat='drift';break
 except rebound.Encounter:stat='close'
 except rebound.Escape:stat='escape'
 return [k,i,j,stat,s.t/365.25,dr,abs(s.energy()/en-1)]
def compare(k,q):
 refs=simulate(q,k,raw=True)
 f=np.r_[1,q[3:5],q[21] if k!=3 else 0][:3 if k==3 else 4]
 dx=[];dv=[]
 for sg in [1,-1]:
  s=build(k,q)
  for j in sorted(np.where(sg*times>=0)[0],key=lambda j:abs(times[j])):
   s.integrate(times[j])
   if j<n:dx.append((sum(w*(p.x*ca[j]+p.y*sa[j]) for w,p in zip(f,s.particles))/sum(f)-refs[j,0]*ca[j]-refs[j,1]*sa[j])*28700)
   else:dv.append((s.particles[0].vz*1731.4568368-refs[j,2])*1000)
 return max(abs(np.array(dx))),max(abs(np.array(dv)))
if __name__=='__main__':
 jobs=[]
 for k in [3,22,31]:
  for i in range(1,5):
   if k==31 and i==2:continue
   z=np.load(f'run{k}_{i}.npy' if k==31 else f'better{k}_{i}.npy')
   q=decode(z[z[:,-1].argmax(),:-1])
   print(k,i,*compare(k,q),flush=True)
   for j in np.linspace(len(z)//2,len(z)-1,16,dtype=int):jobs.append((k,i,j,decode(z[j,:-1])))
 with Pool(5) as pool:res=pool.map(test,jobs,chunksize=1)
 d=pd.DataFrame(res,columns='model chain step state years drift energy_error'.split())
 print(d.groupby(['model','state']).size());d.to_csv('stability.csv',index=False)
