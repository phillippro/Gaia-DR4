"""Re-optimize all CD-35 B pixels, calibrations, templates and shape contrasts.

The velocity argument shifts the full distorted spectrum. Template
coefficients enter both the velocity and shape responses. Iterate the
robust objective on the actual detector coordinates with the calibration
priors active. Use a local Gaussian approximation only at the final mode.
The data reduction never sees a trial orbit.
"""
from profile_merge import *
from scipy.linalg import cholesky_banded,cho_solve_banded
from pathlib import Path
import time,sys
LABEL={
    'nl0':(0.,0.,1.85,.018,.90,16.),
    'nl5':(5.,.75,1.85,.018,.90,16.),
    'nl5zero':(5.,.75,1.85,.018,.90,16.),
    'nl35':(3.5,.75,1.85,.018,.90,16.),
    'nl20':(2.,.75,1.85,.018,.90,16.),
    'nlFine':(5.,.75,1.3,.011,.90,16.),
    'nlWide':(5.,.75,2.55,.027,.90,16.),
    'nlCut':(5.,.75,1.85,.018,.97,16.),
    'nlClip':(5.,.75,1.85,.018,.90,6.25),
    'nlL2':(5.,.75,1.85,.018,.90,1.e12),
    'nlTight':(5.,.25,1.85,.018,.90,16.),
    'nlWeak':(5.,2.25,1.85,.018,.90,16.)}
BASE=H/'nonlinear'
def cholband(G):
    # A shared template spans +/- 2h. Directly use the measured bandwidth.
    i,j=G.nonzero();a=np.max(abs(i-j))
    assert a<25
    band=np.zeros((a+1,G.shape[0]))
    for l in range(a+1):band[l,:len(band[l])-l]=G.diagonal(-l)
    return cholesky_banded(band,lower=True,check_finite=False)
class Segment:
    def __init__(self,h,label):
        self.h=h;d,self.sd,self.step,rough,cut,self.student=LABEL[label]
        self.d=d;self.k=1 if d==0. else 3
        data=pixels(h,cut)
        meta,y=solve(data,self.step,rough,training='profiles')
        assert meta['max_dv']<.001,(h,meta['max_dv'])
        self.t,self.se,dat=data;self.n=n=len(self.t);self.Q=helmert(n)
        self.ix=j=y['idx']
        self.X=dat[:,1]+y['shiftgrid']
        _,self.data,self.w,z,b,q=dat[:,1:].T
        self.Z=np.c_[np.ones(len(j)),z,z*z-1./3.,b,q]
        self.c=y['spectrum'].copy();nc=len(self.c)
        self.p=y['local_parameters'][n:].copy()
        self.lin=y['lin'][n:];self.ref=y['v'].copy()
        A=sparse.diags([1.,-2.,1.],[0,1,2],shape=(nc-2,nc),format='csr')
        self.penalty=(A.T@A)/rough**2+sparse.eye(nc)/.25**2
        # Continuum and atmospheric terms are unconstrained apart from
        # their proper priors. The mean depth of the shared template is fixed.
        l=6;other=np.arange(n*l).reshape(n,l)[:,1:].ravel()
        self.R=np.vstack([np.eye(n*l)[other],np.kron(self.Q,np.eye(l)[0:1])])
        self.jmat=np.c_[j[:,None]+n*np.arange(self.k),n*self.k+j[:,None]*6+np.arange(6)]
        self.initial=y['flux_residual']
        self.initamp=y['amp']
    def design(self,u,c,p,deriv=True):
        # Propagate a distorted template, its slope, and the exact
        # derivatives with respect to the local even and odd coefficients.
        j=self.ix;n=self.n;d=self.d;nc=len(c)
        x=self.X-u[:n][j]
        t=p.reshape(n,6);amp=1.+t[j,0]
        if np.min(amp)<.1:return None
        if self.k>1:
            e=u[n:2*n][j];o=u[2*n:][j]
            weights=np.column_stack([1.-e/d,(e+o)/(2.*d),(e-o)/(2.*d),-o/(4.*d),o/(4.*d)])
            shifts=(0.,-d,d,-2*d,2*d)
        else:
            shifts=(0.,);weights=np.ones((len(j),1))
        ivals=[];basis=[];slope=[];flux=[]
        for i,shift in enumerate(shifts):
            ix,B,V=operator(x+shift,self.step,nc)
            r=np.einsum('ij,ij->i',B,c[ix])
            flux.append(r)
            if deriv:
                ivals.append(ix);basis.append(B*(amp*weights[:,i])[:,None])
                slope.append(-np.einsum('ij,ij->i',V,c[ix]))
        a=sum(f*weights[:,i] for i,f in enumerate(flux))
        pred=amp*a+np.einsum('ij,ij->i',self.Z,t[j,1:])
        if not deriv:return pred
        vel=amp*sum(g*weights[:,i] for i,g in enumerate(slope))
        jac=[vel]
        if self.k>1:
            r,m,p0,z,w=flux
            jac.extend([amp*(m+p0-2.*r)/(2.*d),amp*((m-p0)/(2.*d)-(z-w)/(4.*d))])
        S=mat(np.hstack(ivals),np.hstack(basis),nc)
        S.sum_duplicates();S.eliminate_zeros()
        D=mat(self.jmat,np.column_stack(jac+[a,self.Z]),(self.k+6)*n)
        return pred,S,D
    def objective(self,r,c,p):
        v=self.student
        a=np.sum(v*np.log1p(r*r*self.w/v))
        return .5*np.array([a,c@(self.penalty@c),p@(self.lin*p)])
    def solve_templates(self,G,Y):
        f=cholband(G)
        return cho_solve_banded((f,True),Y,check_finite=False),2.*np.log(f[0]).sum()
    def linearize(self,u,validate=False):
        n=self.n;k=self.k;d=n*k
        pred,S,D=self.design(u,self.c,self.p);r=self.data-pred
        wt=self.w/(1.+self.w*r*r/self.student)
        V=S.T.multiply(wt).tocsr();W=D.T.multiply(wt).tocsr()
        G=(V@S+self.penalty).tocsr()
        U=(V@D).toarray();L=(W@D).toarray()+np.diag(np.r_[np.zeros(d),self.lin])
        a=V@r-self.penalty@self.c
        b=W@r-np.r_[np.zeros(d),self.lin*self.p]
        sol,ld_templates=self.solve_templates(G,np.column_stack([a,U]))
        assert np.max(abs(G@sol[:,0]-a))<1.e-6*(1.+np.max(abs(a)))
        self.dc=sol[:,0];self.response=sol[:,1:]
        T=symmetric(L-U.T@self.response);y=b-U.T@self.dc
        B=self.R@T[d:,:d];A=symmetric(self.R@T[d:,d:]@self.R.T)
        a0=self.R@y[d:]
        self.dp=self.R.T@np.linalg.solve(A,np.column_stack([a0,B]))
        H0=symmetric(T[:d,:d]-T[:d,d:]@self.dp[:,1:])
        rhs=y[:d]-T[:d,d:]@self.dp[:,0]
        self.obj=self.objective(r,self.c,self.p)
        self.ld=ld_templates+2.*np.log(np.diag(np.linalg.cholesky(A))).sum()
        if validate:self.validate(u,pred,S,D,G,U,L,a,b,H0,rhs)
        return H0,rhs
    def deltas(self,dv):
        p=self.dp[:,0]-self.dp[:,1:]@dv
        c=self.dc-self.response@np.r_[dv,p]
        return c,p
    def trial(self,u,dc,dp,f):
        c=self.c+f*dc;p=self.p+f*dp
        try:w=self.design(u,c,p,False)
        except AssertionError:return np.full(3,np.inf)
        return self.objective(self.data-w,c,p) if w is not None else np.full(3,np.inf)
    def validate(self,u,pred,S,D,G,U,L,a,b,H0,rhs):
        rng=np.random.default_rng(199137)
        d=len(u)
        # Numerical derivative includes the dependence of each kernel on
        # the template and the nonlinear Doppler shift.
        x=rng.normal(size=len(a));y=rng.normal(size=len(b))
        def forward(t):
            return self.design(u+t*y[:d],self.c+t*x,self.p+t*y[d:],False)
        g=1.e-6;trial=(forward(g)-forward(-g))/(2.*g)
        self.derivative_error=np.max(abs(trial-S@x-D@y))
        assert self.derivative_error<.00001,self.derivative_error
        # Compare direct conditional minimization with the two Schur steps.
        z=rng.normal(0.,.07,d)
        def loss(q):
            x,y=self.deltas(q);v=np.r_[q,y]
            gx=G@x+U@v-a;gy=self.R@(U.T@x+L@v-b)[d:]
            assert max(max(abs(gx)),max(abs(gy)))<1.e-5
            return .5*(x@(G@x)+v@(L@v))+x@(U@v-a)-v@b
        self.loss_error=abs(loss(z)-loss(z*0.)-(.5*z@H0@z-z@rhs))
        assert self.loss_error<1.e-5,self.loss_error
def check():
    for h in [eligible()[0],eligible()[len(eligible())//2]]:
        for name in ['nl0','nl5','nlWide']:
            a=Segment(h,name);n=a.n;k=a.k
            u=np.r_[a.ref,np.zeros(n*(k-1))]
            pred=a.design(u,a.c,a.p,False)
            np.testing.assert_allclose(a.data-pred,a.initial,atol=2.e-10)
            V,b=a.linearize(u,True)
            if name!='nlWide':
                with np.load(H/f'block_{h:02d}.npz') as z:
                    inds=np.r_[0,5,6][:k];R=np.kron(np.eye(k),a.Q)
                    s=np.concatenate([i*(n-1)+np.arange(n-1) for i in inds])
                    M=z['info'][np.ix_(s,s)]
                    assert max(abs(R@V@R.T-M).ravel())<1.e-4
            uu=u+np.random.default_rng(31852).normal(0.,.31,len(u))
            a.linearize(uu,True)
            print('checks',h,name,a.loss_error,a.derivative_error,flush=True)

if __name__=='__main__' and sys.argv[1]=='check':check()

class Fit:
    def __init__(self,label,segment=Segment,omit=(),tight=False):
        selected=[h for h in eligible() if h not in omit]
        if label=='nlCut' or tight:
            # Require enough usable dates at the tighter transmission cut
            # as well as at the reference cut. Apply the same blind rule.
            tight={int(r['h']) for f in F.glob('status_prod_*.csv') for r in bg.read(f)
                if r['label']=='tight' and r['accepted']=='True'}
            selected=[h for h in selected if h in tight]
        self.parts=parts=[segment(h,label) for h in selected]
        self.k=k=parts[0].k;self.sd=parts[0].sd;self.label=label
        ix=np.concatenate([a.t for a in parts]);se=np.concatenate([a.se for a in parts])
        seg=np.concatenate([np.full(a.n,a.h) for a in parts])
        self.dates=T=np.unique(ix);N=len(T);assert N==22 and min(np.bincount(ix)[T])>=3
        Q=self.Q=helmert(N);self.u=u=N-1
        self.dimension=d=k*u
        q=np.diag((.55*se)**2)
        for sd,idx in [(.060,3*ix+seg%3),(.045,7*ix+seg//3)]:
            Z=sd*bg.groups(idx);q+=Z@Z.T
        H0=block_diag(*[a.Q for a in parts])
        L=np.linalg.cholesky(H0@q@H0.T)
        self.size=s=d+len(L);self.lin=np.r_[np.zeros(d),np.ones(len(L))]
        if k==3:self.lin[u:d]=1./self.sd**2
        j=0
        for a in parts:
            z=a.n-1
            m=proj(a.t,a.Q,z,T,Q);A=a.Q.T@m
            a.W=W=np.zeros((k*a.n,s))
            W[:,:d]=np.kron(np.eye(k),A)
            W[:a.n,d:]=a.Q.T@L[j:j+z]
            j+=z
        self.p=np.zeros(s)
        with np.load(H/'fit_standard.npz') as y:
            assert np.array_equal(T,y['T'])
            self.p[:u]=y['v']
            self.time=y['time']
        if k==3 and label!='nl5zero':
            with np.load(H/'fit_d50_s075.npz') as y:self.p[:d]=y['v']
    def iterate(self,i,verify=False):
        m=self.p
        T=np.diag(self.lin);b=-self.lin*m;ell=.5*(m@(self.lin*m));ld=0.;loss=np.zeros(3)
        for a in self.parts:
            A,r=a.linearize(a.W@m,validate=verify)
            T+=a.W.T@A@a.W;b+=a.W.T@r;ell+=sum(a.obj);ld+=a.ld;loss+=a.obj
        self.prec=symmetric(T);self.score=b
        L=np.linalg.cholesky(self.prec)
        ld+=2.*np.log(L.diagonal()).sum()
        self.laplace=-ell-.5*ld-(self.dimension-self.u)*np.log(self.sd if self.sd>0 else 1.)
        d=np.linalg.solve(self.prec,b)
        self.du=d
        f=1.;delta=[];max_change=0.
        for a in self.parts:
            q=a.W@d;dc,dp=a.deltas(q);delta.append((dc,dp))
            max_change=max(max_change,max(abs(dc)),max(abs(dp)))
        # Require descent in the nonlinear robust objective, including
        # every template roughness penalty and each calibration coordinate.
        while True:
            trial=m+f*d;ev=.5*trial@(self.lin*trial)
            for a,(dc,dp) in zip(self.parts,delta):
                ev+=sum(a.trial(a.W@trial,dc,dp,f))
            if ev<=ell+1.e-7 or f<=.0005:break
            f*=.5
        trace=dict(name=self.label,iteration=i,objective=ell,log_local=self.laplace,delta=ell-ev,
            flux=loss[0],smooth=loss[1],cont=loss[2],prior=.5*(m@(self.lin*m)),gain=f,
            max_dv=max(abs(d[:self.u])),max_du=max(abs(d[:self.dimension])),
            max_cal=max(abs(d[self.dimension:])),max_local=max_change,n_steps=len(m),n_segments=len(self.parts),
            n_dates=len(self.dates),pixels=sum(len(a.ix) for a in self.parts),
            sd_kms=self.sd,velocity_rms=np.std(m[:self.u])*1000.)
        self.trace.append(trace)
        if i%3==0:print(self.label,i,round(ell,7),trace['max_du'],max_change,f,flush=True)
        if max(abs(d[:self.dimension]))<2.e-6 and max_change<5.e-6 and max(abs(d))<.0001 and ev>=ell-2.e-6:
            return True
        if f<=.0005:raise ValueError(trace)
        for a,(dc,dp) in zip(self.parts,delta):
            a.c+=f*dc;a.p+=f*dp
        self.p=trial
        return False
    def fit(self):
        self.trace=[];tic=time.time();BASE.mkdir(exist_ok=True)
        converged=False
        lim=300 if self.label in ('nl20','nlL2','nlWeak') or self.label.startswith('obs') else 60
        for i in range(lim):
            if self.iterate(i,i==0 and self.label in ('nl0','nl5')):converged=True;break
        if not converged:
            # Recompute the normal equations at the last saved mode.
            converged=self.iterate(lim)
        bg.save(BASE/f'trace_{self.label}.csv',self.trace)
        if not converged:
            r=self.trace[-1]
            assert r['max_du']<.0001 and r['delta']<.003,r
            self.p-=r['gain']*self.du
        u=self.u;d=self.dimension;T=self.prec;Q=self.Q
        A=T[:d,d:]@inverse(T[d:,d:])
        M=symmetric(T[:d,:d]-A@T[d:,:d])
        C=inverse(M);np.testing.assert_allclose(C,inverse(T)[:d,:d],atol=1.e-8)
        v=(self.p+self.du)[:d]
        assert np.allclose(v,self.p[:d]+C@(self.score[:d]-A@self.score[d:]),atol=1.e-8)
        vel=1000.*Q.T@v[:u]
        D=C[:u,:u];cov=(Q.T@D@Q+np.mean(np.diag(D))/(u+1))*1.e6
        r=self.trace[-1].copy();r.update(seconds=time.time()-tic,converged=int(converged),n_c=len(T)-len(v),
            sd_rv=np.median(np.sqrt(cov.diagonal())),vel_rms=np.std(vel),max_velocity=max(abs(vel)),
            max_jacobian=max(getattr(a,'derivative_error',0.) for a in self.parts),
            max_loss_error=max(getattr(a,'loss_error',0.) for a in self.parts))
        with np.load(H/'fit_standard.npz') as z:
            r.update(rigid_change=np.std(vel-z['vel']),r_rigid=np.corrcoef(vel,z['vel'])[0,1])
            if self.k==3:
                even,odd=(v[u:].reshape(2,u)@Q)*1000.
                r.update(rigid_vs_odd=np.corrcoef(z['vel'],odd)[0,1],vel_vs_odd=np.corrcoef(vel,odd)[0,1],
                    even_rms=np.std(even),odd_rms=np.std(odd))
        if self.k==3:
            with np.load(H/'fit_d50_s075.npz') as z:
                r.update(difference_linear=np.std(vel-z['vel']),odd_vs_linear=np.corrcoef(z['v'][2*u:]@Q,odd)[0,1])
        np.savez_compressed(H/('fit_'+self.label+'.npz'),T=self.dates,Q=Q,time=self.time,
            C=C,v=v,M=M,b=M@v,vel=vel,cov=cov,sd=self.sd)
        bg.save(BASE/f'run_{self.label}.csv',[r])
        print('completed',r,flush=True)
if __name__=='__main__' and sys.argv[1]!='check':
    label=sys.argv[2].split(',')[int(sys.argv[1])]
    Fit(label).fit()

