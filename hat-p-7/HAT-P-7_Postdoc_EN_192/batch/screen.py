import numpy as np,pandas as pd,rebound as rb,sys,time,os,multiprocessing as mp
D=pd.read_csv('ic.csv')
def start(d,B):
 s=rb.Simulation();s.units=('yr','AU','Msun')
 s.add(m=d.star,r=1.99*.00465047);s.add(m=1.84/1047.35,r=16.9*4.26352e-5,a=3,M=d.Mb)
 s.add(m=d.mass/1047.35,a=d.sma,e=d.ecc,inc=np.pi/18,Omega=d.phi,omega=d.w+np.pi,M=d.Mc)
 if B:s.add(m=.15,a=730,e=.7,inc=np.deg2rad(d.IB),Omega=d.nodeB,omega=d.wB,M=d.MB)
 s.move_to_com();return s
def run(args):
 j,dt,folder=args;d=D.iloc[j//2];s=start(d,j%2);ini=time.time()
 s.integrator='whfast';s.ri_whfast.safe_mode=0;s.ri_whfast.keep_unsynchronized=1;s.dt=dt
 E=s.energy();drift=0;log=[];t0=0;trigger='end'
 if d.qc<8:trigger='direct'
 else:
  for t in range(100,1000001,100):
   s.integrate(t,exact_finish_time=0);s.synchronize()
   b,c=s.orbits()[:2];err=abs(s.energy()/E-1)
   if b.e>.65 or abs(b.a-3)>.8 or err>1e-4 or c.a*(1-c.e)<6.5:
    trigger='switch';break
   drift=max(drift,err);t0=s.t;log.append([t0,b.a,b.e,c.a,c.e,c.a*(1-c.e),err])
 if log:np.save(folder+'/s%d.npy'%j,np.asarray(log))
 return [j,int(d.id),int(d.phase),j%2,trigger,t0,drift,time.time()-ini]
if __name__=='__main__':
 folder=sys.argv[1];os.makedirs(folder,exist_ok=True)
 with mp.Pool(8) as pool,open(folder+'/screen.csv','w') as f:
  print('j,id,phase,B,trigger,t0,drift,sec',file=f,flush=True)
  for row in pool.imap_unordered(run,[(j,float(sys.argv[2]),folder) for j in sorted(range(192),key=lambda j:D.qc[j//2])]):print(*row,sep=',',file=f,flush=True)
