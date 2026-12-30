"""Keplerian integration in projected state and line-of-sight depth.

Use a mixture of local fits at a range of depths as the proposal, with
full importance weights in the final calculation. Curvature, mass
fraction and the line-of-sight velocity are fitted jointly, and the
full Kepler orbit is used at all epochs including in the proposal.
Coordinates:
  [E,N,vE,vN,log(kappa-kappa_escape),atanh(velocity/escape),F,asinh(z/R)]
where R is the projected separation and kappa = mu / |r|^3.
"""
from empirical_arc import *
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

def state(x,plx):
    a=x[:,:2];v=x[:,2:4]
    R=norm(a)
    h=x[:,7];z=R*np.sinh(h)
    r=R*np.cosh(h)
    eta=np.tanh(x[:,5])
    t2=1./np.cosh(x[:,5])**2
    k0=np.sum(v*v,axis=1)/(2.*r*r*t2)
    k=k0+np.exp(x[:,4]);mu=k*r**3
    vz=eta*np.sqrt(2.*k)*r
    mass=mu/gmass(1.,plx)
    # Jacobian from transformed coordinates to dz dvz d ln(m), times
    # two for the unmeasured sign of the line of sight. In this
    # calculation there are no data sensitive to that sign.
    logV=np.log(2.*np.sqrt(2.*k)*r*r*t2)+x[:,4]-np.log(k)
    xyz=np.c_[a,z];vel=np.c_[v,vz]
    return xyz,vel,mu,mass,logV
def determinant(x,plx):
    u=state(x,plx)
    def vector(a):
        r,v,mu,m,lv=state(a,plx)
        return np.c_[r,v,np.log(m),a[:,6]]
    d=1.e-5
    M=np.stack([(vector(x+d*q)-vector(x-d*q))/(2.*d)for q in np.eye(8)],1)
    check=max(abs(abs(np.linalg.det(M))*2./np.exp(u[4])-1.))
    assert check<1.e-5,check
    return check
def physical(arc,x,bounds=True):
    xyz,vel,mu,mass,w=state(x,arc.plx)
    el=to_kepler(xyz,vel,mu)
    P,e,g,E,n,l,a=el
    lo,hi=arc.mlim;p,q=arc.plim
    f=x[:,6]
    lower,upper=getattr(arc,'flim',(.15,.85))
    if bounds:
        ok=(x[:,7]>=0.)&(mass>=lo)&(mass<=hi)&(P>=p)&(P<=q)&(e<=.965)&(f>=lower)&(f<=upper)
        ok&=(norm(xyz[:,:2])>.4*norm(arc.ref[:2]))&(xyz[:,:2]@arc.ref[:2]>0.)
    else:ok=np.ones(len(x),bool)
    ok&=e<1.
    idx=np.flatnonzero(ok)
    if not len(idx):return
    xel=tuple(v[idx]for v in el)
    orb,A,B=elements(xyz[idx],vel[idx],mu[idx],xel)
    t=arc.c.project(predict(orb,arc.t))
    vec=arc.vector(t,f[idx])
    prior=w-np.log((upper-lower)*np.log(hi/lo))+np.log(3./(2.*T**3*np.log(q/p)*.965))-3.*np.log(l)-np.log(np.maximum(e,1.e-16))
    return dict(h=orb,xyz=xyz[idx],v=vel[idx],mu=mu[idx],F=f[idx],mass=mass[idx],power=vec,
                alpha=a[idx],indices=idx,weight=prior[idx])
def verify(arc,x,w):
    a,v,mu=w['xyz'],w['v'],w['mu']
    el=to_kepler(a,v,mu)
    pars,A,B=elements(a,v,mu,el)
    e,j=validate(a,v,mu,el,pars,A,B)
    d=determinant(x[w['indices'][:12]],arc.plx)
    return e,max(d,j)
def prune(X):
    return (np.cosh(np.clip(X[:,5],-10.,10.))<1.e3)&(X[:,4]>-18.)&(X[:,4]<7.)&(X[:,7]<10.)&(X[:,7]>=0.)&(norm(X[:,:2])>1.)

class Depth:
    def __init__(self,arc,depth,seed=None):
        a=arc
        self.a=a;self.h=depth
        self.s=float(1.6 if a.primary else .45)
        f=a.L
        ref=a.ref
        P=ref[:2]@ref[:2]
        r=P**.5*np.cosh(depth)
        k0=.5*sum(ref[2:]**2)/r**2
        self.initial=np.r_[ref,np.log(max(.4*k0,(.30 if a.primary else .05)/np.cosh(depth)**2-k0)),0.,
                      .66 if a.primary else .48]
        # The local fits build proposals only. Bound extreme starts to
        # keep numerical differentiation away from limiting parabolas.
        self.lo=np.r_[ref[:2]-.48*np.sqrt(P),-100.,-100.,-9.,-2.,.145]
        self.hi=np.r_[ref[:2]+.48*np.sqrt(P),100.,100.,1.8,2.,.855]
        if a.k in ('a23','a30'):
            # Start other resolved stellar pairs on their measured arcs.
            self.lo[-1]=.039
            self.lo[4]=-13.
            self.s=.53 if a.k=='a23' else .40
            k=(.0069 if a.k=='a23'else .0036)/np.cosh(depth)**2
            self.initial[4]=np.log(max(5.e-6,.17*k0,k-k0))
            self.initial[6]=.20 if a.k=='a23'else .64
    def prep(self,j):
        a=self.a;m=a.met
        y=m.V*(j*j/(1.+j*j*m.e))
        K=reduced(m,j);K=.5*(K+K.T)
        g=m.g-m.K@(y@(m.V.T@m.g))
        val,U=np.linalg.eigh(K)
        ii=val>1.e-8*max(val)
        self.A=U[:,ii]*np.sqrt(val[ii])
        self.r=(g@U[:,ii])/np.sqrt(val[ii])
    def residual(self,x):
        p=physical(self.a,np.r_[x,self.h][None],False)
        a=p['power'][0]
        m=p['mass'][0];e=p['h'][0,1]
        lo,hi=self.a.mlim
        # Soft protection on excursions outside the sampling prior,
        # used only to find the centres of the mixture components.
        penalty=np.r_[x[4]/7.,x[5],(x[6]-.5)*2.,min(0.,np.log(m/lo))*18.,max(0.,np.log(m/hi))*18.,
                      max(0.,e-.925)*28.]
        return np.r_[a@self.A+self.r,penalty]
    def fit(self,previous=None):
        a=self.a;m=a.met
        x=self.initial
        self.prep(self.s)
        if previous is not None and norm(self.residual(previous))<norm(self.residual(x)):x=previous
        for it in range(2):
            sol=least_squares(self.residual,x,bounds=(self.lo,self.hi),ftol=1.e-9,xtol=1.e-8,
                        x_scale='jac',max_nfev=80)
            x=sol.x
            xx=np.r_[x,self.h]
            p=physical(a,xx[None],False)
            terms=m.terms(p['power'])[0]
            w=np.exp(terms-logsumexp(terms))
            self.s=w@m.j
            if not it:self.prep(self.s)
        H=sol.jac.T@sol.jac
        H+=np.diag(1./np.array([20.,20.,12.,12.,2.,.77,.22])**2)
        self.cov=np.linalg.inv(H)
        lo,hi=a.mlim
        mass=p['mass'][0]
        self.score=logsumexp(terms)+.5*np.linalg.slogdet(self.cov)[1]+p['weight'][0]-.5*sum(sol.fun[-3:]**2)
        self.label=dict(depth=self.h,nfev=sol.nfev,jref=self.s,score=self.score,mt=mass,
              F=x[6],ecc=p['h'][0,1],P=p['h'][0,0],kin=x[4],eta=x[5],x=x[0],y=x[1],vx=x[2],vy=x[3])
        self.x=xx
        return self

class Proposal:
    def __init__(self,arc,nl=14,offset=.5,inflate=1.35):
        self.arc=arc
        hmax=1.65 if arc.primary else 2.0
        grid=(offset+np.arange(nl))*hmax/nl
        parts=[];prev=None
        for h in grid:
            z=Depth(arc,h).fit(prev)
            prev=z.x[:-1]
            parts.append(z)
        self.center=np.stack([m.x for m in parts])
        gradient=np.gradient(self.center,grid,axis=0)
        self.terms=[]
        for i,z in enumerate(parts):
            # Student t components have support over all depths. To
            # follow degeneracies, the local means vary linearly with
            # the line of sight around each reference depth.
            g=gradient[i]
            C=np.outer(g,g)*(.72*hmax/nl)**2
            C[:7,:7]+=inflate**2*z.cov
            self.terms.append(np.linalg.cholesky(C))
        self.terms=np.stack(self.terms)
        L=np.array([p.score for p in parts])
        self.p=.925*np.exp(.66*(L-np.max(L)))
        self.p=.955*self.p/sum(self.p)+.045/nl
        self.dof=6.
        self.meta=[dict(**z.label,prob=self.p[i])for i,z in enumerate(parts)]
    def sample(self,u):
        j=sample(self.p,u[:,0])
        z=ndtri(u[:,1:9])*np.sqrt(self.dof/(2.*gammaincinv(self.dof/2.,u[:,9,None])))
        return self.center[j]+np.einsum('nij,nj->ni',self.terms[j],z)
    def logq(self,x):
        D=8;v=self.dof
        c=gammaln((v+D)/2)-gammaln(v/2.)-.5*D*np.log(v*np.pi)
        arr=[]
        for p,m,G in zip(self.p,self.center,self.terms):
            y=solve_triangular(G,(x-m).T,lower=True)
            arr.append(np.log(p)+c-np.log(np.diag(G)).sum()-.5*(v+D)*np.log1p(np.sum(y*y,axis=0)/v))
        return logsumexp(np.stack(arr),axis=0)
    def simulate(self,u,checks=False):
        X=self.sample(u)
        i=np.flatnonzero(prune(X))
        g=physical(self.arc,X[i])
        if g is None:return
        e,j=verify(self.arc,X[i],g)if checks else (0.,0.)
        k=i[g['indices']]
        g['indices']=k;g['weight']-=self.logq(X[k])
        g['area']=g['xyz'][:,1]*g['v'][:,0]-g['xyz'][:,0]*g['v'][:,1]
        g['x']=X[k]
        return g,e,j


def run_depth(tag,code,form,power,nl,level,rep):
    # Shift the depth grid between independent scrambles, including
    # sub-grids that do not pass through the preferred orbital state.
    arc=Empirical(code,form);arc.diagnostics()
    shift=.15+.7*((rep*.618034+.5)%1.)
    option=Proposal(arc,nl,shift,1.16 if rep%2 else 1.36)
    path=WIN/tag;path.mkdir(exist_ok=True)
    meta=[dict(tag=tag,code=code,form=form,rep=rep,offset=shift,err=arc.c.err,**r)for r in option.meta]
    save(path/f'proposal_{code}_{form}_{rep}.csv',meta)
    compute(tag,code,form,power,rep,level,arc,option)
if __name__=='__main__':
    tag,codes,forms,power,nl,level=sys.argv[1:7]
    a=list(product(codes.split(','),forms.split(',')))
    r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    run_depth(tag,*a[i],int(power),int(nl),level,r)

