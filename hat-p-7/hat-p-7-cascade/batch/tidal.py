from screen import *
import reboundx as rx,itertools
def tides(job):
 j,t0,dt,folder,eps,T=job;d=D.iloc[j//2];s=start(d,j%2);ini=time.time()
 n=s.particles[1].n
 if t0>0:
  s.integrator='whfast';s.ri_whfast.safe_mode=0;s.ri_whfast.keep_unsynchronized=1;s.dt=dt
  for t in range(100,int(round(t0))+1,100):
   s.integrate(t,exact_finish_time=0);s.synchronize()
  b,c=s.orbits()[:2];assert abs(np.load(folder+'/s%d.npy'%j,mmap_mode='r')[-1,2]-b.e)<1e-8
  ss=rb.Simulation();ss.units=('yr','AU','Msun')
  for part in s.particles:ss.add(part.copy())
  ss.t=s.t;s=ss
 s.integrator='ias15';s.ri_ias15.epsilon=eps;p=s.particles
 ex=rx.Extras(s);gr=ex.load_force('gr');gr.params['c']=63241.077;ex.add_force(gr)
 tide=ex.load_force('tides_spin');ex.add_force(tide)
 for k,Q,K,spin,fac in [(0,1e7,.03,7,.08),(1,1e4,.5,10/24,.25)]:
  b=p[k];b.params['k2']=K;b.params['tau']=1/(2*n*Q);b.params['I']=fac*b.m*b.r**2;b.params['Omega']=[0.,0.,2*np.pi*365.25/spin]
 ex.initialize_spin_ode(tide)
 td=2*p[1].r*(p[0].m/p[1].m)**(1/3);s.exit_min_distance=td
 status='bound';qmin=3;eb=0;qc=d.qc;tc=-1;th=-1;pair='';last=0;nextt=t0
 path=folder+'/i%d.csv'%j
 with open(path,'w') as f:
  print('yr,a,e,q,ac,ec,qc,mutual,obliq',file=f)
  while s.t<T:
   nextt=min(T,nextt+20)
   try:s.integrate(nextt,exact_finish_time=0)
   except rb.Encounter:
    dist,i,k=min(((p[i]-p[k]).xyz[0]**2+(p[i]-p[k]).xyz[1]**2+(p[i]-p[k]).xyz[2]**2,i,k) for i,k in itertools.combinations(range(s.N),2))
    pair=str(i)+'-'+str(k);status='disruption' if pair=='0-1' else 'encounter'
   b,c=s.orbits()[:2];q=b.a*(1-b.e);q2=c.a*(1-c.e)
   if not np.isfinite(q+q2):raise ValueError(j)
   if b.a>0 and b.e<1:eb=max(eb,b.e);qmin=min(qmin,q);qc=min(qc,q2)
   if status=='bound':
    if b.d>100:status='lost' if b.e>=1 else 'wide'
    elif b.a>0 and b.a<.1:
     if tc<0:tc=s.t
     if b.e<.1:status='HJ';th=s.t
   if status!='bound' or s.t-last>=199 or s.t>=T or (b.a>0 and b.a<.5):
    I=np.degrees(np.arccos(np.clip(np.cos(b.inc)*np.cos(c.inc)+np.sin(b.inc)*np.sin(c.inc)*np.cos(b.Omega-c.Omega),-1,1)))
    w=np.array(list(p[0].params['Omega']));h=np.array([b.hvec.x,b.hvec.y,b.hvec.z]);psi=np.degrees(np.arccos(np.clip(w@h/np.linalg.norm(w)/np.linalg.norm(h),-1,1)))
    print(s.t,b.a,b.e,q,c.a,c.e,q2,I,psi,sep=',',file=f,flush=True);last=s.t
   if status!='bound':break
 return [j,status,s.t,td,qmin,eb,qc,b.a,b.e,I,psi,tc,th,pair,time.time()-ini]
def batch(folder,dt,ids,nproc,eps=1e-8,T=1e6,fn='tidal.csv'):
 os.makedirs(folder,exist_ok=True)
 with mp.Pool(nproc) as pool,open(folder+'/'+fn,'w') as f:
  print('j,status,t,td,qmin,emax,qcmin,aend,eend,I,psi,compact,HJ,encounter,sec',file=f,flush=True)
  for v in pool.imap_unordered(tides,[(int(j),t,dt,folder,eps,T) for j,t in ids]):print(*v,sep=',',file=f,flush=True)
if __name__=='__main__':
 folder=sys.argv[1];a=pd.read_csv(folder+'/screen.csv');assert len(a)==192
 a=a[a.trigger!='end'].sort_values('t0',ascending=False)
 batch(folder,float(sys.argv[2]),list(zip(a.j,a.t0)),9)
