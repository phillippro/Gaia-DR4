"""Direct tests at the real LP 312-49 observation times.

Integrate Ba, Bb and a dark body. The distant A and Galactic tides are
omitted over this interval. Compare a Jacobi solution to an osculating
superposition, at the same inner phase at the first Keck visit. Both
members contribute to the observed photocentre and line centroid.
"""
from keck_pool import *
from photo import check,iso
from klike import orbit_rv
import rebound
from scipy.special import expit
OUT=BASE/'dynamics'
RAW3=PICK.parent/'triple'
LB=vl.L_B;vel=vl.KV/(1.-LB);cday=299792.458/vel
G0=T**2/(J*Y**2)
def coordinates(p,t):
    t=np.atleast_1d(t)
    P,e,f,A,c,n,w=p
    X=vl.shape(t,P,e,-P*f)
    a=X[...,0]+e
    if X.ndim==2:
        Y=np.c_[-X[:,1]/np.sqrt(1.-e**2),np.sqrt(1.-e**2)*a]*(T/(P*(1.-e*a)))[:,None]
    R=check.matrix(p)
    return np.column_stack((X@R.T,Y@R.T))
def jacobi(s,site,t):
    # B contains the positive reflex of the visible host. Its planet
    # is on the opposite side of the inner barycentre. L is Ba minus Bb.
    l=coordinates(s['L'],t)
    l[:,[2,5]]*=s['sign']
    v=coordinates(s['B'],t)
    m=np.array([s['m1'],s['m2'],s['Bmass']])
    k=site-1;F=(m[1]+(k==1)*m[2])/sum(m)
    assert abs(F-s['fraction'])<1.e-9
    Q=np.stack((F*l,(F-1.)*l,l*(F-k)),axis=1)
    Q[:,k]+=v
    Q[:,2]-=v*(m[k]/m[2])
    assert np.max(abs(np.einsum('bij,i->bj',Q,m)))<1.e-8
    return m,Q
def vector(P):
    return np.array([[p.x,p.y,p.z,p.vx,p.vy,p.vz]for p in P])
def orbit(q,mass):
    x,v=q[...,:3],q[...,3:];d=np.linalg.norm(x,axis=-1);mu=G0*mass
    a=1./(2./d-np.sum(v*v,axis=-1)/mu)
    j=np.linalg.norm(np.cross(x,v),axis=-1)
    e=np.sqrt(np.maximum(0.,1.-j*j/(a*mu)))
    return a,e,a*(1.-e)
def elements(X,m,site):
    h=site-1
    x=X[...,2,:]-X[...,h,:]
    inner=m[h]+m[2]
    u=X[...,1-h,:]-(m[2]*X[...,2,:]+m[h]*X[...,h,:])/inner
    return orbit(x,inner),orbit(u,m.sum())
def start(s,t0,site,eps):
    m,x0=jacobi(s,site,[t0])
    x=x0[0]
    inn,out=elements(x,m,site)
    p,e,_,a,*_=s['L'];a0i=s['B'][3]*(m[site-1]+m[2])/m[2]
    err=max(abs(inn[0]/a0i-1.),abs(out[0]/a-1.),abs(out[1]-e),abs(inn[1]-s['B'][1]))
    assert err<1.e-7,err
    r=rebound.Simulation();r.integrator='ias15';r.ri_ias15.epsilon=eps
    r.G=G0;r.exit_min_distance=2.*RJ;r.exit_max_distance=10.*a;r.dt=s['B'][0]/50.
    for mass,z in zip(m,x):r.add(m=mass,x=z[0],y=z[1],z=z[2],vx=z[3],vy=z[4],vz=z[5])
    r.move_to_com()
    assert np.max(abs(vector(r.particles)-x))<1.e-9
    return m,r,err
def integrate(s,site,t0,tt,eps,stress=False):
    m,R,test=start(s,t0,site,eps);X=np.empty((len(tt),3,6));E=R.energy()
    init=vector(R.particles);err=0.;maxdrift=0.;status='ok';reached=[]
    for sense in (1.,-1.):
        seq=np.flatnonzero((tt>=t0)if sense==1. else(tt<t0))
        seq=seq[np.argsort(sense*tt[seq])]
        r=R.copy();p=r.particles
        try:
            for i in seq:
                r.integrate(float(tt[i]-t0),exact_finish_time=1)
                X[i]=vector(p)
            err=max(err,abs((r.energy()-E)/E))
            reached.append(r.t)
        except (rebound.Encounter,rebound.Escape)as e:
            return None,dict(status=type(e).__name__,stop_t=r.t)
    inn,out=elements(X,m,site)
    org=elements(init,m,site)
    errb=max(float(abs(q[0]/v[0]-1.).max())for q,v in zip([inn,out],org))
    if errb>.5 or np.min(inn[0])<0. or np.min(out[0])<0.:status='large_change'
    if np.min(inn[2])<2.*RJ:status='close_osculating'
    info=dict(status=status,start_error=test,energy=err,span=max(reached)-min(reached),drift=errb,
         emax=inn[1].max(),emin=inn[1].min(),mind=inn[2].min()/RJ,outer_min=out[2].min())
    return X,info
def bands(o):
    u=o.h.data
    t,g,j=u[:,0],u[:,7].astype(bool),o.channel.copy()
    return t[g],np.where(g)[0]
def llsky(o,b,ord0,pos):
    # Call the existing parallax/position integral with the photocentre
    # expression in the along-scan parallax factor. The C++ routine
    # multiplies this by time-dependent distance as in the analytic model.
    h=o.h;u=h.data[ord0]
    loc=(1.-b[:,None])*pos[:,0,:2]+b[:,None]*pos[:,1,:2]
    o.p[ord0]=u[:,5]+np.sum(u[:,1:3]*loc,axis=1)
    ell=o.calc()
    return ell,loc
def rv_diff(X,delta,beta,reference=None):
    # Exposure average from the instantaneous position difference,
    # optionally Taylor-expanded at each endpoint to the retarded time.
    z=X[:,0:2,2].copy()
    if reference is not None:
        z-=X[:,:2,5]*(z-reference[None,:])/cday
    q=vel*np.diff(z.reshape(-1,2,2),axis=1)[:,0]/delta[:,None]
    return q@np.array([1.-beta,beta])
class Model:
    def __init__(self,site):
        self.site=site
        self.f=f=Spectra()
        self.obj=o=Photo('w12','std');h=o.h
        self.t,self.ix=bands(o)
        a=f.time[f.na:];self.dt=f.dt[f.na:]
        self.epochs=np.c_[a-self.dt*.5,a+self.dt*.5].ravel()
        self.t0=a[f.B.m==0].mean()
        self.g=h.data[:,5].copy()
        self.fp=np.arange(0.,365.25*8.,30.)
    def run(self,s,test,eps=1.e-8,epoch='first'):
        site=self.site
        o=self.obj;h=o.h;f=self.f
        h.model=2 if 'A'not in s else 3
        if 'A'in s:h.u[14:21]=s['A']
        h.u[21:28]=s['B']
        o.fainter=(site==2);o.planet_mass=s['Bmass'];o.p[:]=self.g
        assert o.decode(s['U'])
        assert np.max(abs(o.th-s['L']))<1.e-9
        l0=o.calc();h.model-=2
        b=o.beta[o.channel[self.ix]]
        o.frac=0.;o.beta.fill(0.)
        # Independent common total-mass and flux-weighted reconstruction.
        t0=self.t0 if epoch=='first'else 0.
        t=np.r_[self.t,self.epochs,self.t0+self.fp]
        f0=len(self.t);e0=f0+len(self.epochs)
        m,a=jacobi(s,site,t)
        alpha=s['bK'];v0=rv_diff(a[f0:e0],self.dt,alpha)
        ga,xa=llsky(o,b,self.ix,a[:f0])
        V=np.zeros((1,len(f.time)))
        ta=f.time[f.na:];dt=self.dt
        vr=lambda p:orbit_rv(ta,dt,p[None,:])[0]
        z=s['sign']*(s['fraction']-alpha)*vr(s['L'])+(alpha if site==2 else 1.-alpha)*vr(s['B'])
        sign_err=np.max(abs(v0-z))
        if 'A'in s:
            V[:,:f.na]=orbit_rv(f.time[:f.na],f.dt[:f.na],s['A'][None,:])
        assert sign_err<2.e-5 and abs(ga-l0)<1.e-6,(sign_err,ga-l0)
        X,diag=integrate(s,site,t0,t,eps)
        if X is None:return diag
        gn,xn=llsky(o,b,self.ix,X[:f0])
        ds=np.linalg.norm(xa-xn,axis=1)*s['pi']
        v=rv_diff(X[f0:e0],dt,alpha)
        reference=jacobi(s,site,[t0])[1][0,:2,2]
        ret=rv_diff(X[f0:e0],dt,alpha,reference)
        delta=v-v0
        night=f.B.m.astype(bool)
        vx=lambda x:x[night].mean()-x[~night].mean()
        def log(v):
            V[0,f.na:]=v
            return f.density(V,1.5)[0]
        f1=log(v0);f2=log(v);f3=log(ret)
        fixed=f2-f1
        if test not in ('sky','s15'):
            vv=V.repeat(3,axis=0)
            vv[:,f.na:]=np.array([v0,v,ret])
            ks=integrate_k(f,vv,vv,n=52,verify=False)
            assert np.max(abs(ks['s15']-[f1,f2,f3]))<1.e-7
            f1,f2,f3=ks[test]
        if test=='sky':f1=f2=f3=0.
        wz=np.array([1.-alpha,alpha])
        future=(X[e0:,:2,5]-a[e0:,:2,5])@wz*vel
        diag.update(sky_ref=ga,sky_diff=gn-ga,sky_err=abs(ga-l0),v_err=sign_err,
            sky_max=max(ds),sky_Gaia=max(ds[self.ix<h.nGaia]),v_max=max(abs(delta)),v_diff=vx(delta),
            rv_kepler=vx(v0),rv_nbody=vx(v),rv_light=vx(ret),rv_fixed=fixed,rv_log=f2-f1,retarded=f3-f2,
            joint=(f2-f1)+(gn-ga),future1=max(abs(future[self.fp<=365.])),future4=max(abs(future[self.fp<=1461.])),
            future8=max(abs(future)),keck_windows=(ta[-1]-ta[0])/s['B'][0])
        return diag
def collect(tag,b,s,phase,i,count,eps,epoch):
    site=OPS[b][1]
    with np.load(PICK/f'{phase}_{b}_{s}.npz')as v:
        # Systematic draw indices are already randomized. Never coerce
        # inclination or the ambiguous long line-of-sight sign to a pole.
        n=65536
        ix=np.arange(i*count,i*count+count)
        d={k:v[k][ix]for k in ['B','L','U','bK','bG','m1','m2','Bmass','pi','sign','fraction','guard','rep','row','mi','MA']+(['A']if 'A'in v else [])}
    stamp=time.time()
    H=Model(site)
    rows=[]
    for j,k in enumerate(ix):
        a={t:g[j]for t,g in d.items()};start0=time.time()
        q=H.run(a,s,eps,epoch)
        v=dict(tag=tag,b=b,law=s,source=phase,site=site,rep=i,i=int(k),eps=eps,epoch=epoch,t0=H.t0,version=rebound.__version__,
           parent=a['rep'],row=a['row'],sign=a['sign'],mass=a['Bmass'],P=a['B'][0],e=a['B'][1],guard=a['guard'],mutual=a['mi'],ma=a['MA'])
        rows.append(dict(**v,**q,seconds=time.time()-start0))
        if j<2 or (j+1)%10==0:print(tag,b,s,i,j,rows[-1]['status'],round(rows[-1].get('joint',0.),5),round(time.time()-stamp,2),flush=True)
    OUT.mkdir(exist_ok=True)
    vl.write(OUT/f'{tag}_{phase}_{b}_{s}_{epoch}_{i}.csv',rows)
def main():
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    tag,phase,br,law,num,eps,epochs,offset=sys.argv[1:9]
    combos=list(product(br.split(','),law.split(','),epochs.split(',')))
    r,j=divmod(i,len(combos))
    b,t,epoch=combos[j]
    collect(tag,b,t,phase,r+int(offset),int(num),float(eps),epoch)
if __name__=='__main__':main()
