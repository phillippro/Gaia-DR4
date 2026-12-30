"""Independent proposal for a partly resolved physical pair.

Draw eccentricity and eccentric anomaly instead of a Cartesian line-of-
sight velocity and a mass. This cancels the integrable 1/e singularity in
the angular state density. There can be two inclinations of the velocity
for a given sky state. Include both solutions with their own derivative.
No window likelihood or prior support is changed by this transformation.
"""
from depth_arc import *
from scipy.special import ndtr
def complete(X,h,e,E,root):
    R=X[:,:2];V=X[:,2:]
    rho=norm(R);speed=norm(V)
    z=rho*np.sinh(h);r=rho*np.cosh(h)
    s=e*np.cos(E);g=e*np.sin(E)
    a=np.sum(R*V,axis=1)/(r*speed);b=z/r
    c=g/np.sqrt(1.-s*s)
    d=c/np.hypot(a,b)
    # a cos(delta) + b sin(delta) = c. Restrict cos(delta)>0
    # because speed is the nonnegative projected velocity magnitude.
    inc=np.arctan2(b,a)+root*np.arccos(np.clip(d,-1.,1.))
    co=np.cos(inc);si=np.sin(inc)
    ok=(np.abs(d)<1.)&(co>1.e-8)
    co=np.maximum(co,1.e-8)
    vz=si*speed/co
    mu=r*(speed/co)**2/(1.+s)
    # Volume element in z, v_z and log mass. The common factor e
    # is returned separately so that it never has to divide 1/e.
    jac=r*speed/(co**2*(1.+s)*np.sqrt(1.-s*s)*np.maximum(1.e-20,abs(b*co-a*si)))
    return np.c_[R,z],np.c_[V,vz],mu,ok,jac

def verify_anomaly(X,h,e,E,root,valid):
    ii=valid[:20];base=np.c_[h[ii],e[ii],E[ii]]
    def value(t):
        r,v,mu,ok,jac=complete(X[ii],*t.T,root[ii])
        return np.c_[r[:,2],v[:,2],np.log(mu)]
    eps=1.e-6
    A=np.stack([(value(base+q*eps)-value(base-q*eps))/(2.*eps)for q in np.eye(3)],axis=1)
    jac=complete(X[ii],*base.T,root[ii])[-1]*e[ii]
    return max(abs(abs(np.linalg.det(A))/jac-1.))
class Anomaly:
    def __init__(self,a,run=0):
        self.a=a
        n=a.n
        # Estimate a four-parameter conditional sky proposal at the
        # reference separation, after integrating all linear nuisances.
        q=a.X;G=np.vstack([-a.L*q,q])
        m=a.met
        K=reduced(m,.16)
        g=m.g-m.K@(m.V@((m.V.T@m.g)/(.16**(-2)+m.e)))
        cov=np.linalg.inv(G.T@K@G)
        self.A=(K@G)@cov
        self.x0=a.ref-g@G@cov
        self.C=np.linalg.cholesky(cov)
        self.u=5.
        self.sc=[1.20,1.50,1.05,1.32][run%4]
        self.p0=.5 if run%4==3 else .91
        self.f=.46 if run%3 else .49
        self.sf=.145 if run%3 else .2
        self.ht=.80 if run%2 else .58
        # For a Kepler orbit r < 2 a. This cutoff lies beyond every
        # permitted configuration in the local branch.
        rmax=2.*(gmass(a.mlim[1],a.plx)*(a.plim[1]/T)**2)**(1./3.)
        self.end=np.arccosh(rmax/(.4*norm(a.ref[:2])))+.01
    def propose(self,H,ECC,E,root,F):
        a=self.a
        X=np.broadcast_to(a.ref,(len(H),4))
        xyz,v,mu,ok,_=complete(X,H,ECC,E,root)
        m=mu/gmass(1.,a.plx)
        mu=gmass(np.where(ok,np.clip(m,*a.mlim),np.sqrt(np.prod(a.mlim))),a.plx)
        r2=norm(xyz)**2
        proj=np.sum(xyz*v,axis=1)/r2
        coef=np.maximum(-.28,-mu/(r2**1.5))
        proj=np.clip(proj,-.45,.45)
        acc=coef[:,None]*a.ref[:2]
        jerk=coef[:,None]*(a.ref[2:]-3.*a.ref[:2]*proj[:,None])
        delta=(acc@a.U.T)*(.5*a.t**2)+(jerk@a.U.T)*(a.t**3/6.)
        pred=self.x0-a.vector(delta+a.Rlin,F)@self.A
        return pred
    def simulate(self,u,checks=False):
        a=self.a
        # Truncated exponential depth; truncated Gaussian mass fraction.
        taper=-np.expm1(-self.ht*self.end)
        h=-np.log1p(-u[:,0]*taper)/self.ht
        e=.965*u[:,1];E=T*u[:,2]
        lower,upper=getattr(a,'flim',(.15,.85))
        pl,ph=ndtr((np.array([lower,upper])-self.f)/self.sf)
        t=ndtri(pl+u[:,3]*(ph-pl));F=self.f+self.sf*t
        root=np.where(u[:,4]<self.p0,-1.,1.)
        prob=np.where(root<0.,self.p0,1.-self.p0)
        center=self.propose(h,e,E,root,F)
        df=self.u
        y=ndtri(u[:,5:9])*np.sqrt(df/(2.*gammaincinv(df/2.,u[:,9,None])))
        X=center+self.sc*y@self.C.T
        xyz,v,mu,ok,jac=complete(X,h,e,E,root)
        mt=mu/gmass(1.,a.plx)
        ok&=(mt>=a.mlim[0])&(mt<=a.mlim[1])
        ok&=(norm(X[:,:2])>.4*norm(a.ref[:2]))&(X[:,:2]@a.ref[:2]>0.)
        idx=np.flatnonzero(ok)
        if not len(idx):return
        el=to_kepler(xyz[idx],v[idx],mu[idx])
        good=(el[0]>=a.plim[0])&(el[0]<=a.plim[1])
        idx=idx[good]
        if not len(idx):return
        el=tuple(p[good]for p in el)
        orb,A,B=elements(xyz[idx],v[idx],mu[idx],el)
        err=vol=0.
        if checks:
            err,vol=validate(xyz[idx],v[idx],mu[idx],el,orb,A,B)
            vol=max(vol,verify_anomaly(X,h,e,E,root,idx))
            assert max(abs(el[1]-e[idx]))<1.e-10
            assert max(abs(np.sin(.5*(el[3]-E[idx]))))<1.e-8
            assert vol<2.e-5,vol
        # Fold the two indistinguishable signs of z. Cancel e and .965
        # with the corresponding prior terms. All remaining proposal
        # densities are present, including the root and the anomaly.
        logq=gammaln((df+4.)*.5)-gammaln(df*.5)-2.*np.log(df*np.pi)-4.*np.log(self.sc)-np.log(np.diag(self.C)).sum()
        logq=logq-.5*(df+4.)*np.log1p(np.sum(y*y,axis=1)/df)
        logq+=np.log(prob*self.ht/(T*taper)) - self.ht*h
        logq-=.5*t*t+np.log(np.sqrt(2.*np.pi)*self.sf*(ph-pl))
        norm0=np.log(3./(T**3*np.log(a.plim[1]/a.plim[0])*(upper-lower)*np.log(a.mlim[1]/a.mlim[0])))
        weight=norm0+np.log(jac[idx])-3.*np.log(el[5])-logq[idx]
        sky=a.c.project(predict(orb,a.t))
        power=a.vector(sky,F[idx])
        area=X[idx,1]*X[idx,2]-X[idx,0]*X[idx,3]
        return dict(indices=idx,h=orb,xyz=xyz[idx],v=v[idx],mass=mt[idx],F=F[idx],alpha=el[6],
                    weight=weight,power=power,area=area),err,vol

def run_anomaly(tag,code,form,power,level,rep):
    a=Empirical(code,form)
    a.diagnostics()
    option=Anomaly(a,rep)
    compute(tag,code,form,power,rep,level,a,option)
if __name__=='__main__':
    tag,codes,forms,power,level=sys.argv[1:6]
    pairs=list(product(codes.split(','),forms.split(',')))
    r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(pairs))
    run_anomaly(tag,*pairs[i],int(power),level,r)
