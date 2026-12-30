from search import *
from pathlib import Path
def readrv():
 x=pd.read_csv('raw/vel.csv')
 assert x.source_id.dtype==np.int64 and not x.duplicated(['source_id','transit_id']).any()
 x['t']=x.obs_time_rv-2739.375
 valid=lambda s:s.astype(str).str.lower().isin(['true','t','1','1.0'])
 x['good']=valid(x.rv_validity_flag)&~valid(x.rv_assumed_sb2)&np.isfinite(x.t+x.radial_velocity+x.radial_velocity_error)&(x.radial_velocity_error>0)&(abs(x.radial_velocity)<1000)
 print('Gaia RV',len(x),x.source_id.nunique(),'usable',x.good.sum(),x[x.good].source_id.nunique())
 return dict(list(x.groupby('source_id')))
def velocity(r,v,rv,a):
 nr=0 if rv is None else len(rv)
 if not nr:return dict(nraw=0,nrv=0,rv_status='no_epochs')
 rv=rv[rv.good].sort_values('t')
 k=dict(nraw=nr,nrv=len(rv),rv_days=rv.t.apply(np.floor).nunique())
 if len(rv)<14 or k['rv_days']<8:return dict(**k,rv_status='too_few')
 m=Model(r,v,rv)
 z=np.array(a['k2_z'])
 b=m.fit(z,ref=z,maxeval=250)
 z3=np.array(a['k3_z'])
 d=m.fit(np.r_[b.z,z3[6:]],ref=z,maxeval=250)
 alt=m.fit(z3,ref=z,maxeval=250)
 if delta(m,b,alt)>delta(m,b,d):d=alt
 k.update(rv_status='fit' if b.ok and d.ok and b.rv_rank==5 and d.rv_rank==7 else 'review',
    joint_bic=delta(m,b,d),joint_P=d.els[-1,0],joint_e=d.els[-1,1],joint_amp=amp(d),
    joint_al_gain=m.n*np.log(b.rss/d.rss),joint_rv_gain=m.nr*np.log(b.rv_rss/d.rv_rss),
    rv_K=np.linalg.norm(d.rv_beta[-2:]),joint_boundary=d.bound,rv_rms0=np.sqrt(np.mean((solve(m.rvdesign(b.z),m.ry)[0]/m.rw)**2)),
    rv_rms1=np.sqrt(np.mean((solve(m.rvdesign(d.z),m.ry)[0]/m.rw)**2)))
 return k

def mass(au,p,central):
 # Dark-companion conditional mass under a Jacobi hierarchy.
 from scipy.optimize import brentq
 f=au**3/(p/365.25)**2
 return brentq(lambda q:q**3-f*(q+central)**2,0,max(100.,10*f+10*central))
def dynamics(r,a):
 import rebound
 plx=a['plx_fit']
 if not plx>0:return dict(dyn_status='nonpositive_parallax')
 order=np.argsort(np.asarray(a['elements'])[:,0])
 orbits=[];central=1.;track={}
 for j in order:
    P,e,phase=a['elements'][j]
    B,A,G,F=a['coeff'][j]
    p1=np.hypot(A+G,B-F);p2=np.hypot(A-G,B+F)
    ang=(p1+p2)/2
    inc=np.arccos(np.clip((p1-p2)/(p1+p2),-1,1))
    plus=np.arctan2(B-F,A+G);minus=np.arctan2(B+F,A-G)
    node=.5*(plus+minus);omega=.5*(plus-minus)+np.pi
    q=mass(ang/plx,P,central)
    track['mass'+str(j+1)]=q
    central+=q
    orbits.append([q,((P/365.25)**2*central)**(1/3),e,inc,node,omega,phase*TAU,P])
 track.update(crossing=bool(any(i[1]*(1+i[2])>=o[1]*(1-o[2]) for i,o in zip(orbits,orbits[1:]))))
 if max(u[0] for u in orbits)>4:return dict(**track,dyn_status='mass_outside_model')
 tmax=min(30*orbits[-1][-1],2000*orbits[0][-1])
 def evolve(mask):
    sim=rebound.Simulation()
    sim.G=TAU**2/365.25**2
    sim.integrator='ias15'
    sim.add(m=1.)
    for j,(q,ax,e,inc,node,omega,M,P) in enumerate(orbits):
        change=np.pi if mask&(1<<j) else 0.
        sim.add(m=q,a=ax,e=e,inc=inc,Omega=node+change,omega=omega+change,M=M)
    sim.move_to_com()
    E0=sim.energy()
    sim.exit_min_distance=.00465
    sim.exit_max_distance=10*orbits[-1][1]
    for t in np.geomspace(.1*orbits[0][-1],tmax,90):
        try:sim.integrate(t)
        except (rebound.Escape,rebound.Encounter):return 0,sim.t
        if abs(sim.energy()/E0-1)>1e-5:return -1,sim.t
        if any(o.e>=1 or not .5<o.a/par[1]<2 for o,par in zip(sim.orbits(),orbits)):return 0,sim.t
    return 1,tmax
 # Four distinct node assignments, after removing the common reflection.
 tests=[evolve(i) for i in range(4)]
 return dict(**track,dyn_status='tested',survived=sum(x==1 for x,t in tests),numerical=sum(x<0 for x,t in tests),
     days_integrated=tmax,outer_cycles=tmax/orbits[-1][-1],first_stop=min(t for x,t in tests),trials=tests)
def deep(r,v,a):
 m=Model(r,v)
 b=m.baseline();q,els,bank=library(m,b)
 basis=bank.reshape(-1,m.n)
 _,g=np.unique(np.floor(m.t),return_inverse=True)
 R=b.R-q@(q.T@b.R)
 def score(Y):
    Y=Y-q@(q.T@Y)
    Y/=np.maximum(1.e-14,np.linalg.norm(Y,axis=0))
    return np.sum(np.square((basis@Y.astype('f')).reshape(-1,4,Y.shape[1])),axis=1).max(axis=0)
 peak=float(score(R[:,None])[0])
 assert abs(peak-a['peak'])<1.e-5
 rng=np.random.default_rng(int(r.source_id)+13401)
 R=R/np.sqrt(np.maximum(.05,1-(q*q).sum(1)))
 # Sequential futility stopping only. A positive family test always uses all trials.
 exceed=0;done=0
 for stop in (2047,8191,65535,131071):
    while done<stop:
        n=min(stop-done,192)
        Y=R[:,None]*rng.choice([-1.,1.],size=(g.max()+1,n))[g]
        exceed+=int(np.sum(score(Y)>=peak));done+=n
    if exceed>=6:break
 return dict(deep_n=done,deep_exceed=exceed,deep_p=(exceed+1)/(done+1),complete_null=done==131071)

