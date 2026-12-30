"""Second sampler for the short arcs of partially resolved primaries.

Parameterize radial position by asinh(z/rho) and radial velocity by
v_z / v_escape. At fixed values of these two quantities curvature k
and F are far better aligned with the measurements than log mass and
eccentricity. Fit the conditional distribution locally through fourth
order only to build a proposal. Evaluate the full Kepler solution and
the exact measure and jitter integral on every weighted draw.
"""
from host_arc import *
from scipy.optimize import least_squares

def state_rate(x,parallax):
    # x = E N vE vN log(k) F eta h
    rho=norm(x[:,:2]);h=x[:,7]
    r=rho*np.cosh(h);z=rho*np.sinh(h)
    k=np.exp(x[:,4]);vz=x[:,6]*r*np.sqrt(2.*k)
    mu=k*r**3
    # Jacobian (h,eta,log k) -> (z,vz,log mass).
    # Account for both nodes without a factor in the sampling density.
    logjac=np.log(2.*np.sqrt(2.*k)*r*r)
    return np.c_[x[:,:2],z],np.c_[x[:,2:4],vz],mu,mu/gmass(1.,parallax),logjac
def jac_check(x,p):
    def f(q):
        z,v,u,m,w=state_rate(q,p)
        return np.c_[z,v,np.log(m),q[:,5]]
    h=1.e-5
    G=np.stack([(f(x+h*q)-f(x-h*q))/(2.*h)for q in np.eye(8)],axis=2)
    d=max(abs(abs(np.linalg.det(G))*2./np.exp(state_rate(x,p)[-1])-1.))
    assert d<1.e-5,d
    return d
def prior(a,x,valid_only=True):
    z,v,mu,m,J0=state_rate(x,a.plx)
    P,e,g,E,n,l,alpha=to_kepler(z,v,mu)
    lo,hi=a.mlim;b,c=a.plim;q,s=a.flim
    ok=(m>=lo)&(m<=hi)&(P>=b)&(P<=c)&(e<=.965)&(x[:,5]>=q)&(x[:,5]<=s)
    ok&=(norm(z[:,:2])>.4*norm(a.ref[:2]))&(z[:,:2]@a.ref[:2]>0.)
    if valid_only:w=ok
    else:w=np.ones(len(x),bool)
    l0=J0-np.log((s-q)*np.log(hi/lo))+np.log(3./(2.*T**3*np.log(c/b)*.965))
    logp=l0-3.*np.log(l)-np.log(np.maximum(e,1.e-15))
    return np.flatnonzero(ok),logp,(z[w],v[w],mu[w],m[w]),tuple(t[w]for t in (P,e,g,E,n,l,alpha))
class Rate:
    def __init__(self,a,rep,nh=11,nv=14):
        self.a=a;self.rep=rep
        self.df=7.
        self.j=(.52 if a.k=='a23'else .39)*[1.,1.1,1.,.92][rep%4]
        self.scale=[1.08,1.22,1.15,1.04][rep%4]
        # Fixed subspace for smooth proposal building. Linear and
        # polynomial displacement of A1 and A2-A1, each in E and N.
        Z=sky.D(a.t,a.U,5)
        X=block_diag(Z,Z)
        m=a.met
        Y=m.V*(self.j**2/(1.+self.j**2*m.e))
        K=reduced(m,self.j)
        g=m.g-m.K@(Y@(m.V.T@m.g))
        v0=-np.r_[a.Bcurve,a.Rcurve]
        self.half=.5*v0@(K@v0)+v0@g
        A=X.T@K@X
        e,U=np.linalg.eigh((A+A.T)*.5)
        ii=e>max(e)*1.e-12
        self.M=np.sqrt(e[ii])[:,None]*U[:,ii].T
        self.r=U[:,ii].T@(X.T@(g+K@v0))/np.sqrt(e[ii])
        self.step=2.e-5*np.r_[10.,10.,1.,1.,1.,1.]
        self.m0=.0069 if a.k=='a23'else .0036
        self.frac=.20 if a.k=='a23'else .65
        # A small fraction of the proposal covers very large depths.
        zmax=2.*(gmass(a.mlim[1],a.plx)*(a.plim[1]/T)**2)**(1./3.)
        hmax=np.arccosh(zmax/(.4*norm(a.ref[:2])))+.01
        cut=min(1.7,hmax*.92)
        self.edge=np.r_[np.linspace(0.,cut,nh+1),hmax]
        self.vedge=np.linspace(-1.,1.,nv+1)
        self.comp=[];self.meta=[]
        # Short arcs are phase-degenerate. Shift each grid independently.
        center=.5+.20*np.sin(rep*3.8)
        for i,(ha,hb)in enumerate(zip(self.edge,self.edge[1:])):
            h=ha+center*(hb-ha)
            for j,(va,vb)in enumerate(zip(self.vedge,self.vedge[1:])):
                v=va+(1.-center)*(vb-va)
                self.calibrate(v,h,va,vb,ha,hb)
        score=np.array([b['score']for b in self.meta])
        p=np.exp(.67*(score-max(score)))
        self.prob=.966*p/sum(p)+.034/len(p)
        for q,r in zip(self.meta,self.prob):q['prob']=r
        self.low,self.width,self.center,self.C,self.inv,self.ld=[np.stack(x)for x in zip(*self.comp)]
    def approx(self,x,v,h):
        R=x[:,:2];W=x[:,2:4];F=x[:,5]
        r=norm(R)*np.cosh(h);k=np.exp(x[:,4]);vel=v*r*np.sqrt(2.*k)
        l=((R*W).sum(1)+r*np.tanh(h)*vel)/(r*r)
        speed=((W*W).sum(1)+vel*vel)/(r*r)
        c=np.c_[R,W]-self.a.ref
        b=-k[:,None]*R
        j=-k[:,None]*(W-3.*l[:,None]*R)
        s=k[:,None]*((-2.*k+3.*speed-15.*l*l)[:,None]*R+6.*l[:,None]*W)
        t=np.c_[c,b,j,s]
        return np.c_[-F[:,None]*t,t]@self.M.T+self.r
    def calibrate(self,v,h,va,vb,ha,hb):
        x0=np.r_[self.a.ref,np.log(self.m0),self.frac]
        R=np.array([15.,15.,5.,5.,.9,.35])
        def loss(x):
            return np.r_[self.approx(x[None],v,h)[0],(x-x0)/R]
        def jac(x):
            z=np.diag(self.step)
            y=self.approx(np.vstack([x+z,x-z]),v,h)
            return np.vstack([((y[:6]-y[6:])/(2.*self.step[:,None])).T,np.diag(1./R)])
        lo=x0-2.7*R;hi=x0+2.7*R
        if 'ordered'in self.a.form:
            lo[-1]=self.a.flim[0];hi[-1]=self.a.flim[1];x0[-1]=min(.48,x0[-1])
        fit=least_squares(loss,x0,jac,ftol=1.e-7,xtol=1.e-7,gtol=1.e-7,max_nfev=15,
            bounds=(lo,hi),x_scale='jac')
        cov=np.linalg.inv(fit.jac.T@fit.jac)
        G=np.linalg.cholesky(cov)*self.scale;ld=sum(np.log(np.diag(G)))
        dim=np.r_[vb-va,hb-ha]
        self.comp.append((np.r_[va,ha],dim,fit.x,G,np.linalg.inv(G),ld))
        xx=np.r_[fit.x,v,h][None]
        good,pr,(xyz,vel,mu,m),el=prior(self.a,xx,False)
        w=pr[0]
        # Truncate only the density used for allocating grid points.
        # Cells with no admissible best fit remain in the distribution.
        if not len(good):
            w=max(w,-28.)-2.5
        score=-.5*sum(fit.fun**2)+ld+np.log(dim.prod())+w
        self.meta.append(dict(v=v,h=h,k=np.exp(fit.x[4]),F=fit.x[5],mass=m[0],ecc=el[1][0],
              valid=int(bool(len(good))),score=score,niter=fit.nfev))
    def simulate(self,u,checks=False):
        a=self.a
        idx=sample(self.prob,u[:,0])
        pair=self.low[idx]+self.width[idx]*u[:,1:3]
        df=self.df
        y=ndtri(u[:,3:9])*np.sqrt(df/(2.*gammaincinv(df/2.,u[:,9,None])))
        data=self.center[idx]+np.einsum('nij,nj->ni',self.C[idx],y)
        q=np.c_[data,pair]
        i=np.where((q[:,4]>-30.)&(q[:,4]<0.)&(norm(q[:,:2])>1.))[0]
        if not len(i):return
        ep,pr,(xyz,vel,mu,mt),el=prior(a,q[i])
        if not len(ep):return
        use=i[ep]
        orb,A,B=elements(xyz,vel,mu,el)
        ve=je=0.
        if checks:
            ve,je=validate(xyz,vel,mu,el,orb,A,B)
            je=max(je,jac_check(q[use[:16]],a.plx))
        lq=gammaln((df+6.)*.5)-gammaln(df*.5)-3.*np.log(df*np.pi)
        lq=lq-.5*(df+6.)*np.log1p((y*y).sum(1)/df)
        lq+=np.log(self.prob[idx])-np.log(self.width[idx].prod(1))-self.ld[idx]
        F=data[use,5]
        s=a.vector(a.c.project(predict(orb,a.t)),F)
        return dict(h=orb,mass=mt,F=F,weight=pr[ep]-lq[use],xyz=xyz,v=vel,power=s,
                    indices=use,alpha=el[6],area=xyz[:,1]*vel[:,0]-xyz[:,0]*vel[:,1]),ve,je
def run():
    tag,codes,forms,power,level=sys.argv[1:6]
    jobs=list(product(codes.split(','),forms.split(',')))
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(jobs))
    code,form=jobs[i]
    a=host(code,form);a.diagnostics()
    option=Rate(a,rep,11+rep%3,14+rep%4)
    d=WIN/tag;d.mkdir(exist_ok=True)
    save(d/f'rate_{code}_{form}_{rep}.csv',option.meta)
    compute(tag,code,form,int(power),rep,level,a,option)
if __name__=='__main__':run()
