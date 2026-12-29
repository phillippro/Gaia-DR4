from joint import *
import rebound,multiprocessing as mp
from scipy.stats import qmc,beta
cent=1/np.array([1.10187086,1.06921297,10.50002211])
width=.0025
tb=pd.read_csv('slots.csv')
p=fit()[0].x
P0=np.exp(p[0]);epoch=2460042.803-2457936.875
def ret(t):
 _,q=orbit(t,P0,p[1],p[2],p[4],p[5],p[6],p[7],1)
 return t-q*p[7]*P0*np.sqrt(1-p[1]**2)/(2*pi*C)
te=ret(np.r_[T,tb.bjd.values-2457936.875])
order=np.argsort(te);order=order[te[order]>2459750-2457936.875]
ts=te[order[0]]
mass=15/332946;M=.93
a0=((M+mass+9.3)*(P0/365.2568983)**2)**(1/3)*9.3/(M+mass+9.3)
K0=2*pi*1731.45684*a0*np.sin(p[4])/P0/np.sqrt(1-p[1]**2)
baseline=orbit(te,P0,p[1],p[2],p[4],p[5],p[6],K0,a0*p[3])[0]
def one(q):
 j,P,e,phase,inc,node,w=q
 ax=(P/365.25)**(2/3)*mass/(M+mass)**(2/3)
 k=2*pi*1731.45684*ax*np.sin(inc)/P/np.sqrt(1-e**2)
 v=orbit(te,P,e,phase-ts*2*pi/P,inc,node,w,k,ax*p[3])[0]
 s1=rebound.Simulation();s1.units=('day','AU','Msun');s1.add(m=M)
 s1.add(m=mass,P=P,e=e,inc=inc,omega=w+pi,Omega=node,M=phase)
 s1.add(m=9.3,P=P0,e=p[1],inc=p[4],Omega=p[5],omega=p[6]+pi,M=p[2]+ts*2*pi/P0)
 s1.move_to_com();s1.integrator='whfast';s1.dt=P/20
 s1.exit_min_distance=.99/215.032;s1.exit_max_distance=7
 star=s1.particles[0]
 try:
  for l in order:
   s1.integrate(te[l]-ts);v[l]=star.vz*1731.45684-baseline[l]
 except (rebound.Encounter,rebound.Escape):return np.full_like(v,np.nan)
 return v
def grid(seed,n):
 L=[]
 for j in range(4):
  u=qmc.Sobol(6,seed=seed+11*j).random_base2(n)
  P=.95*(12.5/.95)**u[:,0] if j==3 else (cent[j]+width*(2*u[:,0]-1))**-1
  e=beta.ppf(u[:,1]*beta.cdf(.5,.867,3.03),.867,3.03)
  L.extend(np.c_[np.full(len(u),j),P,e,2*pi*u[:,2],np.arccos(1-2*u[:,3]),2*pi*u[:,4],2*pi*u[:,5]])
 return np.array(L)
if __name__=='__main__':
 with mp.Pool(6) as pool:
  for seed in [673,567,1023,804]:
   q=grid(seed,9);v=np.array(pool.map(one,q,chunksize=8))
   np.savez_compressed('bank%d.npz'%seed,q=q,v=v)
   print(seed,np.isfinite(v[:,0]).sum(),flush=True)
