import rebound as rb,reboundx as rx, numpy as np,pandas as pd,time,sys,os,multiprocessing as mp,warnings
D=pd.read_csv('draws.csv')
def sim(arg):
 k,B,T,step,eps=arg;d=D.iloc[k];start=time.time()
 s=rb.Simulation();s.units=('yr','AU','Msun');s.integrator='ias15';s.ri_ias15.epsilon=eps
 s.add(m=d.star,r=1.99*.00465047)
 s.add(m=1.84/1047.35,r=16.9*4.26352e-5,a=3,M=d.Mb)
 s.add(m=d.mass/1047.35,a=d.sma,e=d.ecc,inc=np.pi/18,Omega=d.phi,omega=d.w+np.pi,M=d.Mc)
 if B:s.add(m=.15,a=730,e=.7,inc=np.deg2rad(d.IB),Omega=d.nodeB,omega=d.wB,M=d.MB)
 s.move_to_com();p=s.particles
 # Newtonian precursor, switch at excitation. Restore synchronized state.
 n0=p[1].n;E=s.energy();s.integrator='whfast';s.dt=.075;s.ri_whfast.safe_mode=0;s.ri_whfast.keep_unsynchronized=1
 for tt in range(200,1000001,200):
  s.integrate(tt,exact_finish_time=0);s.synchronize()
  b,c=s.orbits()[:2];drift=abs(s.energy()/E-1)
  if b.e>.55 or abs(b.a-3)>.5 or c.a*(1-c.e)<7 or drift>.003:break
 trigger=s.t
 if trigger>=999999 or drift>.003 or b.e>=1 or b.a<1 or b.e>.9:return [k,B,'skip',trigger]+[None]*13+[trigger,drift]
 snap=rb.Simulation();snap.units=('yr','AU','Msun')
 for particle in p:snap.add(particle.copy())
 s=snap;s.t=trigger;s.integrator='ias15';s.ri_ias15.epsilon=eps;p=s.particles
 ex=rx.Extras(s);gr=ex.load_force('gr');gr.params['c']=63241.077;ex.add_force(gr)
 tide=ex.load_force('tides_spin');ex.add_force(tide)
 n=n0
 for j,Q,K,spin,fac in [(0,1e7,.03,7,.08),(1,1e4,.5,10/24,.25)]:
  b=p[j];b.params['k2']=K;b.params['tau']=1/(2*n*Q);b.params['I']=fac*b.m*b.r**2;b.params['Omega']=[0.,0.,2*np.pi*365.25/spin]
 ex.initialize_spin_ode(tide)
 td=2*p[1].r*(p[0].m/p[1].m)**(1/3);s.exit_min_distance=td
 status='bound';qmin=3;emin=d.ecc;emax=d.ecc;amax=3;amin=3;ibmax=10;ebmax=0.;qcm=d.qc;hj=0;log=[]
 for t in np.arange(step,T+step,step):
  try:s.integrate(trigger+min(t,T),exact_finish_time=0)
  except rb.Encounter:
   status='encounter'
   break
  b,c=s.orbits()[:2];dist=b.d
  if b.a<0 or b.e>=1:
   if dist>100:status='lost';break
   continue
  if dist>100:status='wide';break
  q=b.a*(1-b.e);qmin=min(qmin,q);amin=min(amin,b.a);amax=max(amax,b.a);ebmax=max(ebmax,b.e)
  I=np.rad2deg(np.arccos(np.clip(np.cos(b.inc)*np.cos(c.inc)+np.sin(b.inc)*np.sin(c.inc)*np.cos(b.Omega-c.Omega),-1,1)))
  ibmax=max(I,ibmax);emax=max(emax,c.e);emin=min(emin,c.e);qcm=min(qcm,c.a*(1-c.e))
  if b.a<.1 and b.e<.1:status='HJ';break
  if not np.isfinite(q):raise ValueError('nan')
  if t%(step*10)==0:log.append([s.t,b.a,b.e,q,I,c.a,c.e])
 b,c=s.orbits()[:2]
 if status=='encounter' and b.d<=td:status='disrupted';qmin=min(qmin,b.d)
 if log:np.savetxt(folder+'/t%d_%d.csv'%(k,B),log,delimiter=',',header='yr,a,e,q,I,ac,ec',fmt='%.9g')
 return [k,B,status,s.t,td,qmin,amin,amax,ebmax,ibmax,emin,emax,qcm,b.a,b.e,c.e,time.time()-start,trigger,drift]
if __name__=='__main__':
 folder=sys.argv[1];os.makedirs(folder,exist_ok=True)
 jobs=[(k,B,float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5])) for k in map(int,sys.argv[2].split(',')) for B in [0,1]]
 flags=pd.read_csv("uniform/result.csv");jobs=[v for v in jobs if (v[0],v[1]) in [(12,0),(20,1),(31,1),(1,1)] and len(flags[(flags.k==v[0])&(flags.B==v[1])&(flags.status=="flag")&(flags.t>10000)])]
 with mp.Pool(4) as pool,open(folder+'/result.csv','w') as f:
  print('k,B,status,t,td,qmin,amin,amax,ebmax,Imax,ecmin,ecmax,qcmin,aend,eend,ecend,sec,trigger,drift',file=f)
  for v in pool.imap_unordered(sim,jobs):print(*v,sep=',',file=f,flush=True)
