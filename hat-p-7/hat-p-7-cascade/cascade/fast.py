import rebound as rb, numpy as np,pandas as pd,time,sys,os,multiprocessing as mp
D=pd.read_csv('draws.csv')
def fast(arg):
 k,B,T,dt=arg;d=D.iloc[k];start=time.time()
 s=rb.Simulation();s.units=('yr','AU','Msun');s.integrator='whfast';s.dt=dt;s.ri_whfast.safe_mode=0;s.ri_whfast.keep_unsynchronized=1
 s.add(m=d.star)
 s.add(m=1.84/1047.35,a=3,M=d.Mb)
 s.add(m=d.mass/1047.35,a=d.sma,e=d.ecc,inc=np.pi/18,Omega=d.phi,omega=d.w+np.pi,M=d.Mc)
 if B:s.add(m=.15,a=730,e=.7,inc=np.deg2rad(d.IB),Omega=d.nodeB,omega=d.wB,M=d.MB)
 s.move_to_com();E=s.energy()
 status='stable';emax=d.ecc;ebmax=0.;qcm=d.qc;log=[];drift=0
 for t in np.arange(200,T+200,200):
  s.integrate(t,exact_finish_time=0);s.synchronize()
  b,c=s.orbits()[:2]
  drift=max(drift,abs(s.energy()/E-1));emax=max(emax,c.e);qcm=min(qcm,c.a*(1-c.e));ebmax=max(ebmax,b.e)
  log.append([s.t,b.a,b.e,c.a,c.e,c.a*(1-c.e),drift])
  if b.e>.55 or abs(b.a-3)>.5 or c.a*(1-c.e)<7 or drift>.003:
   status='flag';break
 np.savetxt(folder+'/t%d_%d.csv'%(k,B),log,delimiter=',',header='yr,a,e,ac,ec,qc,drift',fmt='%.8g')
 return [k,B,status,s.t,ebmax,emax,qcm,drift,b.a,b.e,c.e,time.time()-start]
if __name__=='__main__':
 folder=sys.argv[1];os.makedirs(folder,exist_ok=True)
 jobs=[(k,B,float(sys.argv[3]),float(sys.argv[4])) for k in map(int,sys.argv[2].split(',')) for B in [0,1]]
 with mp.Pool(int(sys.argv[5])) as pool,open(folder+'/result.csv','w') as f:
  print('k,B,status,t,ebmax,ecmax,qcmin,drift,aend,eend,ecend,sec',file=f)
  for v in pool.imap_unordered(fast,jobs):print(*v,sep=',',file=f,flush=True)
