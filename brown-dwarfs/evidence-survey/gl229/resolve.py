"""Link wide-orbit posterior samples to the *original* binary observables.
Use common mass, parallax, outer line-of-sight speed and image origins. No
extra observation of the dynamical mass or orbit-derived sky positions.

Outer A/B hierarchy is Keplerian as in the wide fits. The inner triple can
be resolved with IAS15, initialized at the first GRAVITY exposure. 'sat'
here means an object orbiting the Ba+Bb pair. The historical positions have
unresolved, band-dependent photocentres. Remove the imported mean/covariance
before adding back simulated offsets. Do not reuse a published inner fit.
"""
from proposal import *
from pathlib import Path
import sys
sys.path.insert(0,str(D.parent/'scripts'))
import dynamics as dy
import rebound
from scipy.stats import qmc
from scipy.linalg import block_diag
import warnings
K='42581'
fac=AU/(86400.*YR)
def snapshot(o,mass,ref_t):
    # Vector pointing from the Ba-Bb barycentre to the extra companion.
    # The wide model parameterizes the opposite vector (B's reflex).
    return dy.relative(o,mass/MJ,T0-ref_t,'B')
def elem(x):
    a=(x[6]/MJ*(x[0]/YR)**2)**(1./3.)
    return np.r_[a,x[1],np.deg2rad(x[2:5]),-TAU*x[5]]
def triple(x,mass,cstate,eps=1.e-9):
    q=1.-x[6]/mass;f=x[7]
    assert .0<=q<=.100001
    relative=dy.state(elem(x),x[6]/MJ,1.,0.)[[0,1,4,2,3,5]]
    s=rebound.Simulation()
    s.G=TAU**2
    for m,v in [(x[6]*(1.-f),-q*cstate-f*relative),(x[6]*f,-q*cstate+(1.-f)*relative),(mass-x[6],(1.-q)*cstate)]:
        if m>0.:s.add(m=m/MJ,x=v[0],y=v[1],z=v[2],vx=v[3],vy=v[4],vz=v[5])
    s.move_to_com()
    s.integrator='ias15';s.ri_ias15.epsilon=eps
    s.dt=.015*x[0]/YR;s.exit_min_distance=.0006;s.exit_max_distance=100.
    return s
def propagate(s,f,plx,t,check=False):
    assert (np.diff(t)>=0).all() or (np.diff(t)<=0).all()
    a,b=s.particles[0],s.particles[1]
    out=np.empty((len(t),6))
    energy=s.energy()
    for i,z in enumerate(t):
        s.integrate((float(z)-T0)/YR)
        out[i,:]=[(b.x-a.x)*plx,(b.y-a.y)*plx,(b.vz-a.vz)*fac,
                ((1.-f)*a.x+f*b.x)*plx,((1.-f)*a.y+f*b.y)*plx,((1.-f)*a.vz+f*b.vz)*fac]
    if check:assert abs(s.energy()/energy-1.)<1.e-6
    return out
def observed(p,x,plx,total,cstate,wide,eps=1.e-9):
    """Arguments wide = outer B barycentre speed. Total in MJ.
    Return measured Bb minus Ba sky separation, relative radial speed,
    and common velocity of the Ba+Bb pair at the relevant times.
    """
    if cstate is None:
        z=orbit(x,p.allt,plx)
        return z[:p.nt,:2],z[p.nt:,2],wide
    s=triple(x,total,cstate,eps)
    z=propagate(s,x[7],plx,p.sorted_t)[p.undo]
    return z[:p.nt,:2],z[p.nt:,2],wide+z[p.nt:,5]
def prep(p):
    idx=np.argsort(p.allt)
    p.sorted_t=p.allt[idx];p.undo=np.argsort(idx)
    return p
def flatten(x,z):
    r,v,w=z
    return np.r_[r.ravel(),(v[:,None]*[-x[7],1.-x[7]]+np.asarray(w).reshape(-1,1)).ravel()]
def deterministic(p,x):
    z=orbit(x,p.allt)
    return flatten(x,(z[:p.nt,:2],z[p.nt:,2],0.))
def guide(p,x,regular=1.e-6):
    """Compute a translation in the conditional proposal, never the target.
    Project changes to sky position and both RVs into inner nuisance elements.
    The translation depends on the outer draw only. Its Jacobian is one.
    """
    z=orbit(x,p.allt)
    A=p.cparg(x,z[:p.nt])
    def val(d):
        u=A.copy();u[:,:2]+=d
        return .5*p.cp(u,x[9])[:,0]
    h=.0003;H=np.zeros((p.nt,2,2))
    for j,d in enumerate(np.eye(2)*h):
        H[:,j,j]=(val(d)-2*val(0.)+val(-d))/(h*h)
    H[:,0,1]=H[:,1,0]=(val([h,h])+val([-h,-h])-val([h,-h])-val([-h,h]))/(4.*h*h)
    ev,V=np.linalg.eigh(H)
    H=(V*np.maximum(ev,1.)[:,None,:])@V.transpose(0,2,1)
    C=np.diag(rv_e.ravel()**2+x[10]**2)+np.kron(np.eye(len(tr)),np.full((2,2),p.shared**2))
    J=np.linalg.inv(C);a=J.sum(0);J-=np.outer(a,a)/a.sum()
    W=block_diag(*H,J)
    ix=np.r_[:6,7]
    u=cube(p,x)
    def Y(e):return deterministic(p,p.transform(u+e))
    U=np.eye(len(x))[ix]*1.e-6
    A=np.column_stack([(Y(d)-Y(-d))/(2.e-6) for d in U])
    L=A.T@W@A
    Q=-np.linalg.solve(L+regular*np.diag(np.diag(L)),A.T@W)
    out=np.zeros((len(x),len(W)));out[ix]=Q
    assert np.allclose(out[:,-14:].sum(1),0.,atol=1.e-9)
    return out
def direct(p,x,z):
    cp,rv=p.components(x,*z)
    return -.5*cp[p.live].sum()+rv
def distribution(j,partition=None,rep=-1):
    h=dy.HOSTS[j]
    if partition is None:folder='added'
    else:folder='anchors%02d'%partition
    paths=list(dy.list_results(K,j,[folder]))
    if rep==-1:return dy.load(K,j,[folder],minruns=3 if partition is None else 2)[:4]
    fn,info=paths[rep]
    with np.load(fn) as r:return r['x'],r['meta'],dy.probability(r['lw']),info['logz']
def original():
    d=dy.config(K)
    with np.load(D.parent/'inputs'/'42581_photocentre.npz') as r:
        d['xy']+=r['shift_mas'];d['ci']-=r['covariance_mas2']
    o=read(D.parent/'inputs'/'42581_imaging.csv')
    y=np.array([[float(r['east']),float(r['north'])] for r in o])
    np.testing.assert_allclose(y.ravel(),d['xy'])
    C=np.zeros((20,20))
    for i,r in enumerate(o):
        a,b,z=[float(r[k]) for k in ('sigma_e','sigma_n','rho')]
        C[2*i:2*i+2,2*i:2*i+2]=[[a*a,z*a*b],[z*a*b,b*b]]
    np.testing.assert_allclose(C,d['ci'],atol=1.e-10)
    return d
def im_ll(C,delta):
    L=np.linalg.cholesky(C)
    y=np.linalg.solve(L,delta.T)
    return -.5*np.sum(y*y,axis=0)-np.log(np.diag(L)).sum()
class Photos:
    def __init__(self,m,seed,d=5):
        self.m=m;self.raw=original()
        self.cameras=np.kron(m.cam[:,None]==m.cam[None,:],np.eye(2))
        self.ti=m.d['ti'];self.band=np.array([0]*6+[1,2,2,3])
        u=qmc.Sobol(23,scramble=True,seed=int(seed)).random_base2(d)
        self.ratios=u[:,:3];self.date=self.ti+u[:,3:13]-.5;self.phase=u[:,13:23]
        self.eye=np.eye(20)
    def base(self,s,bpred):
        B=s[1]**2*self.eye+s[5]**2*self.cameras
        old=im_ll(self.m.d['ci']+B,bpred-self.m.d['xy'])
        return self.raw['ci']+B,bpred-self.raw['xy'],old
    def offsets(self,x,plx,random_phase=True,positions=None):
        # Mean anomaly is uniform for dates lacking an externally specified
        # phase. Independent phase per date is a conservative stress test.
        if positions is None:
            t=T0+x[0]*self.phase if random_phase else self.date
            positions=orbit(x,t,plx)[...,:2]
        ratio=np.column_stack([self.ratios,np.full(len(self.ratios),x[8])])
        factor=ratio/(1.+ratio)-x[7]
        return (positions*factor[:,self.band,None]).reshape(len(ratio),20)
    def delta(self,arg,offsets):
        C,d,old=arg
        y=im_ll(C,d+offsets)
        return logsumexp(y)-np.log(len(y))-old
def identity():
    p=prep(Phase())
    m=dy.Model(K);photo=Photos(m,38217)
    data=original();q=dy.Model(K,data=data)
    rows=[]
    response=guide(p,p.init)
    for j in (0,2,3):
        X,M,w,z=distribution(j,None,0)
        h=dy.HOSTS[j];ix=np.argsort(w)[-4:]
        A=X[ix];B=M[ix];k=m.nw+7*len(h)
        pred=dy.predict(m,A,h,m.d['ti'])[0][:,:,:2].reshape(len(A),20)
        rv=dy.predict(m,A,h,tr)[2][:,:,2]
        wide=dy.predict(m,A[:,:m.nw],'',tr)[2][:,:,2]
        l=m.batch(A,h,False)[0];r=q.batch(A,h,False)[0];assert len(l)==4
        for i,b in enumerate(B):
            c=photo.base(A[i,k:],pred[i])
            d=photo.delta(c,np.zeros((1,20)))
            np.testing.assert_allclose(d,r[i]-l[i],atol=2.e-7)
            sat=h.find('B')
            x=p.init.copy()
            total=b[5];x[6]=total-(b[9+3*sat] if sat>=0 else 0.)
            plx=b[7];f=x[7]
            orb=A[i,m.nw+7*sat:m.nw+7*sat+7] if sat>=0 else None
            v=snapshot(orb,total,m.ref) if sat>=0 else np.zeros(6)
            s=triple(x,total,v)
            assert abs(sum(z.m for z in s.particles)*MJ-total)<1.e-8
            check=propagate(s,f,plx,[T0],True)[0]
            np.testing.assert_allclose(check[:3],orbit(x,T0,plx),atol=1.e-6)
            if sat>=0:
                expected=dy.additional([T0-m.ref],orb,total/MJ,plx,False)[0]
                np.testing.assert_allclose(check[3:],expected,atol=1.e-6)
            v1=observed(p,x,plx,total,v,wide[i])
            v2=observed(p,x,plx,total,v,wide[i],1.e-11)
            X1=flatten(x,v1);X2=flatten(x,v2)
            np.testing.assert_allclose(X1,X2,atol=.0001,rtol=1.e-8)
            k0=orbit(x,p.allt,plx)
            base=(k0[:p.nt,:2],k0[p.nt:,2],rv[i])
            delta=X1-flatten(x,base)
            if sat<0:
                np.testing.assert_allclose(delta,0.,atol=1.e-6)
                np.testing.assert_allclose(direct(p,x,v1),direct(p,x,base),atol=1.e-6)
            rows.append(dict(model=j,rep=i,photo_error=d-r[i]+l[i],mass_error=x[6]-sum(z.m for z in list(s.particles)[:2])*MJ,
                         velocity_error=max(abs(X1-X2)),lnL_error=direct(p,x,v1)-direct(p,x,v2),
                         maxCP=max(abs(delta[:-14])),maxRV=max(abs(delta[-14:])),Pshift=(response@delta)[0]*p.scale[0]))
    write('identities',rows)
    print('Max', {k:max(abs(a[k]) for a in rows) for k in rows[0]},flush=True)
if __name__=='__main__':identity()

