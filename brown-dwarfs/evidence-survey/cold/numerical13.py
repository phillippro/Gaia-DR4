"""Osculating three-body checks of the extra circumbinary solutions.

Initialize in Jacobi coordinates at J2017.5. Compare the independent
Kepler sums to IAS15 at every measured stellar epoch. Refit all linear
terms, retaining the full normalization of the Gaussian integral.
"""
from long13 import *
import rebound
from scipy.linalg import solve_triangular
LB=vf.LB
def state(t,q):
    x,y=check.orbit(np.atleast_1d(t)*Y/(1.-LB),*q[:3])
    D=check.matrix(q).T
    return np.c_[x@D,y@D*(Y/(1.-LB))]
def orbit(x,m):
    r=x[:3];v=x[3:];rad=np.linalg.norm(r);gm=T*T*m
    h=np.cross(r,v)
    inv=2./rad-v@v/gm
    a=1./inv
    e=np.cross(v,h)/gm-r/rad
    return a,e
def system(z,ma,m0,m1,eps):
    a,b=m0/J,m1/J;M=ma+a;MT=M+b
    I=state(0.,z[2:9])[0];O=state(0.,z[16:])[0]
    X=np.stack([I+O,O-I*(ma/a),-O*(M/b)])
    masses=np.array([ma,a,b])
    assert np.max(abs(masses@X))<2.e-9
    sim=rebound.Simulation();sim.G=T*T;sim.integrator='ias15';sim.ri_ias15.epsilon=eps
    for m,v in zip(masses,X):sim.add(m=m,x=v[0],y=v[1],z=v[2],vx=v[3],vy=v[4],vz=v[5])
    sim.move_to_com()
    a0,e0=orbit(X[1]-X[0],M);a1,e1=orbit(X[2]-O,MT)
    p0=z[2]*(1.-LB)/Y;p1=z[16]*(1.-LB)/Y
    err=max(abs((a0**3/M)**.5/p0-1.),abs((a1**3/MT)**.5/p1-1.),abs(np.linalg.norm(e0)-z[3]),abs(np.linalg.norm(e1)-z[17]))
    assert err<1.e-7,err
    sim.dt=.01*min(p0,p1);sim.exit_min_distance=.0095;sim.exit_max_distance=max(30.,7.*a1)
    return sim,(a0,a1,p0,p1,err)
def readout(ps):
    return np.array([[b.x,b.y,b.z,b.vx,b.vy,b.vz]for b in ps])
def elements(M,V,scales):
    i=V[1]-V[0];o=V[2]-(M[:2]@V[:2])/M[:2].sum()
    a,e=orbit(i,M[:2].sum());b,f=orbit(o,M.sum())
    drift=max(abs(a/scales[0]-1.),abs(b/scales[1]-1.))
    ec=max(np.linalg.norm(e),np.linalg.norm(f))
    cut=min(a*(1.-np.linalg.norm(e)),b*(1.-np.linalg.norm(f)))
    return drift,ec,cut
def sky(h,z,track):
    h.model=0;D,y,C=h.design(np.log(z[:2]/.006)/9.)
    f=h.extra+6
    t,u,v,_,_,_,_,b,d,_,_=h.data.T
    ok=b==0
    assert track.shape==(sum(ok),2)
    D[np.flatnonzero(ok),f]+=(u[ok]*track[:,0]+v[ok]*track[:,1])*d[ok]
    R=solve_triangular(np.linalg.cholesky(C),np.c_[D,y],lower=True)
    Z=np.zeros((h.extra,R.shape[1]));Z[:,:h.extra]=np.eye(h.extra)
    R=np.vstack((R,Z));Q,B=np.linalg.qr(R[:,:-1])
    q=Q.T@R[:,-1];err=R[:,-1]-Q@q
    ell=-np.log(abs(B.diagonal())).sum()-.5*(np.linalg.slogdet(C)[1]+err@err+(len(y)-h.K)*np.log(T))
    return ell,solve_triangular(B,q)[f]
def actual(sim,t):
    E=sim.energy();delta=0.;out=np.zeros((len(t),6))
    for side in (-1,1):
        ids=np.flatnonzero(t<0.)if side<0 else np.flatnonzero(t>=0.)
        ids=ids[np.argsort(abs(t[ids]))]
        s=sim.copy();b=s.particles[0]
        for j in ids:
            s.integrate(t[j])
            delta=max(delta,abs((s.energy()-E)/E))
            out[j]=b.x,b.y,b.z,b.vx,b.vy,b.vz
    return out,delta
def evolve(sim,a,cycles,limit):
    s=sim.copy();p=s.particles;E=s.energy()
    mm=np.array([b.m for b in p]);maxd=0.;mind=10.;peak=0.;en=0.
    stop=min(cycles*a[3],limit*a[2])
    event=''
    try:
        # Check closer to the initial epoch as well as throughout the run.
        for t in np.unique(np.r_[np.linspace(.1,1.,6)*min(stop,a[3]),np.linspace(stop/128.,stop,128)]):
            s.integrate(t)
            d,e,l=elements(mm,readout(p),a)
            en=max(en,abs(s.energy()/E-1.))
            maxd=max(d,maxd);mind=min(mind,l);peak=max(peak,e)
            if d>.50 or e>=1. or l<.0095:
                event='drift' if d>.50 else 'eccentricity' if e>=1. else 'pericentre';break
    except (rebound.Encounter,rebound.Escape) as ex:event=type(ex).__name__
    return dict(time=s.t,cycles=s.t/a[3],inner_turns=s.t/a[2],event=event,survived=int(not event),drift=maxd,peri=mind,peak_e=peak,err_energy=en)
def run(key,case,rep,tag,store,label,n,cycles,eps,mode,limit):
    file=label.replace('/','_')+'_'+str(rep)+'.npz'
    h=build(key,label.split('/')[3]);d=vf.dataset(key,case)
    assert axis_factor(label.split('/')[3])==1.
    with np.load(vf.STORE/store/file)as z:
        w=vf.norm(z[mode])if mode!='none'else np.full(len(z['z']),1./len(z['z']))
        seed=vf.nums('test_dyn13_'+store+file+'_'+mode);rg=np.random.default_rng(seed)
        idx=np.minimum(len(w)-1,np.searchsorted(w.cumsum(),(np.arange(n)+rg.random())/n));rg.shuffle(idx)
        x,o,a,m0,m1,spec,obs,guard=[z[k][idx]for k in ['x','z','ms','m0','ma','spec','obs','guard']]
    t=h.data[h.data[:,7]==0.,0]*(1.-LB)/Y
    r=(d.t-vf.tdb(ll.JD))/Y
    t0=np.r_[t,r];rows=[];start=monotonic()
    for j,z in enumerate(o):
        sim,sc=system(z,a[j],m0[j],m1[j],eps)
        test=state(t0,z[2:9])+state(t0,z[16:])
        L0,pi=sky(h,z,test[:len(t),:2])
        rv=test[len(t):,5]*vf.V*1.e3/Y
        rv0=(vf.rv(d.t,x[j:j+1])+vf.rv(d.t,spec[j:j+1]))[0]
        qrv=abs(rv-rv0).max();qgls=abs(L0-obs[j,0])
        assert qrv<1.e-4 and qgls<2.e-5,(qrv,qgls)
        row=dict(key=key,case=case,label=label,rep=rep,seed=seed,mode=mode,i=j,index=int(idx[j]),eps=eps,M0=m0[j],M1=m1[j],P0=sc[2],P1=sc[3],
             e0=z[3],e1=z[17],apsis=guard[j],state_error=sc[4],rv_check=qrv,qr=qgls,version=rebound.__version__)
        try:
            B,err=actual(sim,t0)
            L1,pi1=sky(h,z,B[:len(t),:2])
            rv1=B[len(t):,5]*vf.V*1.e3/Y
            l0,l1=d.loglike(d.v-np.stack([rv0,rv1]))
            skymax=np.max(np.linalg.norm(B[:len(t),:2]-test[:len(t),:2],axis=1))*pi
            row.update(energy=err,sky_max=skymax,rv_max=abs(rv1-rv0).max(),delta_sky=L1-L0,delta_rv=l1-l0,delta=L1-L0+l1-l0)
            row.update(evolve(sim,sc,cycles,limit))
        except (rebound.Encounter,rebound.Escape)as ex:row.update(event='data_'+type(ex).__name__,survived=0)
        rows.append(row)
        if j and j%100==0:print(j,monotonic()-start,flush=True)
    dest=vf.OUT/tag;dest.mkdir(exist_ok=True,parents=True)
    save=dest/(label.replace('/','_')+'_'+mode+'_'+str(rep)+'.csv')
    vf.save(save,rows,list(dict.fromkeys(k for z in rows for k in z)))
    print(label,n,sum(r['survived']for r in rows),monotonic()-start,flush=True)
if __name__=='__main__':
    tag,settings,count,turns,eps,cap=sys.argv[1:7];idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    s=settings.split(',');rep,j=divmod(idx,len(s))
    store,key,case,frame,dest,law,mode=s[j].split('/')
    run(key,case,rep,tag,store,'/'.join([key,case,frame,dest,law]),int(count),int(turns),float(eps),mode,int(cap))
