"""Fit a Keplerian trajectory directly to all calibrated AL intensities.

No expansion of the relative motion in powers of time. Re-evaluate the
empirical template at both predicted positions, remove the sky, tilt
and brightness on each CCD, and constrain the position of the centre
of mass to a 5-parameter astrometric solution with one colour term.
The same unknown detector zero points are retained in the polynomial
and Kepler fits. Fit several independent starts in depth and velocity.
"""
from depth_arc import *
class Detector:
    def __init__(self,code,form='base',arc=None):
        self.arc=arc=arc or Empirical(code,form)
        self.c=c=arc.c;self.q=q=c.q;self.a=a=arc.a
        self.h=8;self.p=a.pdim1;self.b=c.b
        self.t=q.t
        self.U=q.U
        self.lin=(a.A[:,:4]@arc.ref)*q.width
        self.center=a.S[:,c.absolute];self.index=c.opt
        u=a.pdim1
        self.start=a.pdim1
        self.flag=np.ones(len(q.t),bool)
        self.disp=1.e-5*np.r_[np.full(4,10.),np.ones(4)]
        self.lt=np.r_[arc.ref[:2]-.49*norm(arc.ref[:2]),-115.,-115.,-9.5,-2.,.12,0.,
                         np.full(c.opt,-np.inf),np.log(.06),np.full(c.b-c.opt-1,-.33)]
        self.gt=np.r_[arc.ref[:2]+.49*norm(arc.ref[:2]),115.,115.,1.7,2.,.88,2.7,
                           np.full(c.opt,np.inf),np.log(12.),np.full(c.b-c.opt-1,.33)]
    def project(self,x,all_epochs=True):
        xyz,v,mu,m,logv=state(x,self.arc.plx)
        el=to_kepler(xyz,v,mu);orb,A,B=elements(xyz,v,mu,el)
        pos=predict(orb,self.t)
        d=np.einsum('ijk,jk->ij',pos,self.U)
        return d,m,orb,xyz,v
    def separate(self,x):
        w=np.diag(self.disp)
        a=np.vstack([x,x+w,x-w])
        d,m,orb,xyz,v=self.project(a)
        grad=(d[1:9]-d[9:])/(2.*self.disp[:,None])
        # Soft limits to prevent excursions far beyond the mass range
        # for either source. Report whether the limit was active.
        lo,hi=self.arc.mlim
        b=np.c_[np.maximum(0.,np.log(m/hi)),np.minimum(0.,np.log(m/lo)),np.maximum(0.,orb[:,1]-.965)]*30.
        # Differentiate the smooth quantities before applying the
        # one-sided penalties. A finite displacement across a mass
        # boundary otherwise mixes active and inactive derivatives.
        features=np.c_[np.log(m),np.log(m),orb[:,1]]
        g=(features[1:9]-features[9:])*(15./self.disp[:,None])
        g[:,b[0]==0.]=0.
        self.mass=m[0];self.xyz=xyz[0];self.v=v[0];self.orbit=orb[0]
        return d[0],grad.T,b[0],g.T
    def start_at(self,x):
        p=self.c.p
        return np.r_[x,p[self.c.par]]
    def parameters(self,p):
        c=self.c
        x=p[:8]
        z=p[8:]
        v=z[self.index];r=1./(1.+np.exp(-v))
        w=self.a.X@z[self.index+1:]
        return x,z,r,w
    def nominal(self,x):
        d=self.project(x[None])[0][0]
        sky=self.c.avg(d)
        g=self.arc.vector(sky[None],x[6:7])
        m=self.arc.met
        ell=m.terms(g)[0];rho=m.j[np.argmax(ell)]
        t=((g@m.K+m.g)@m.V)[0]
        k=rho**2/(1.+rho**2*m.e)
        y=(k*t)@m.V.T
        b=self.c.mu-(g[0]-y)@self.c.M.T
        p=self.c.p[self.c.par]+b
        return np.clip(np.r_[x,p],self.lt+1.e-7,self.gt-1.e-7)
    def loss(self,p):
        a=self.a;c=self.c
        x,z,r,w=self.parameters(p)
        d,G,e,Me=self.separate(x)
        delta=d-self.lin
        S=self.center@z[:self.index]
        B=S-self.arc.L*self.lin-x[6]*delta
        # Component 1 has the negative mass fraction of D, the
        # light centre has the additional positive light fraction.
        loc=(B+r*d-self.q.ref)/self.q.width
        y,amp,_,(hh,ss,ff,ww)=a.reduce(a.template(loc,d/self.q.width,r,w))
        h=hh/self.q.width[:,None];s=ss/self.q.width[:,None]
        J=(s+h*(r-x[6]))[:,:,None]*G[:,None,:]
        J[:,:,6]=-h*delta[:,None]
        F=ff+h*(d*r*(1.-r))[:,None]
        J=np.concatenate([J,h[:,:,None]*self.center[:,None,:],F[:,:,None],ww[:,:,None]*a.X[:,None,:]],axis=2)
        v,L,chi=a.loss(y)
        wt=1./(1.+chi/((a.m-3.)*a.cut**2))
        fac=(wt/np.maximum(v,1.e-12)-v)/np.maximum(chi,1.e-12)
        M=J*v[:,None,None]+y[:,:,None]*fac[:,None,None]*np.einsum('ij,ijk->ik',y,J)[:,None,:]
        self.J=np.vstack([M.reshape(-1,len(p)),np.c_[Me,np.zeros((len(e),self.b))]])
        self.Y=np.r_[(v[:,None]*y).ravel(),e]
        self.L=L;self.chi=chi;self.amp=amp
        self.y=y;self.H=J;self.db=h;self.dd=s+h*r;self.dx=d;self.pos=loc;self.p=p
        self.penalty=e@e;self.B=B;self.r=r;self.w=w
        return self.Y
    def jac(self,p):
        if not np.array_equal(p,self.p):self.loss(p)
        return self.J
    def verify(self,p):
        self.loss(p);G=self.J
        er=0.
        for i in range(3):
            u=np.cos(np.arange(len(p))*(i+2.41))
            u[4:8]*=.01;u[8+self.index:]*=.01
            B=G@u
            for h in (2.e-5,2.e-6,2.e-7,2.e-8):
                plus=self.loss(p+u*h);minus=self.loss(p-u*h)
                if np.any((plus[-3:]==0.)!=(minus[-3:]==0.)):continue
                A=(plus-minus)/(2.*h)
                er=max(er,max(abs(A-B))/max(1.,max(abs(B))))
                break
            else:raise ArithmeticError('non-differentiable mass or eccentricity boundary')
        assert er<5.e-5,er
        # Compare independently propagated barycentric and
        # photocentric models, including angular positioning.
        self.loss(p)
        x,z,r,w=self.parameters(p)
        orig=z[:self.index].copy()
        orig[:4]+=(x[6]-self.arc.L)*self.arc.ref
        b=self.center@orig-x[6]*self.dx
        assert max(abs(b-self.B))<1.e-8
        return er
    def fit(self,start):
        res=least_squares(self.loss,start,self.jac,x_scale='jac',bounds=(self.lt,self.gt),
                         max_nfev=160,ftol=2.e-10,xtol=1.e-10,gtol=1.e-6)
        self.loss(res.x)
        return res
    def info(self,result,verify=True):
        c=self.c;x=result.x
        err=self.verify(x)if verify else 0.
        phys,z,r,w=self.parameters(x)
        E,N,V,U=phys[:4];f=phys[6]
        pm=z[2:4]+(f-self.arc.L)*self.arc.ref[2:]
        sep=np.hypot(E,N)
        return dict(loss=self.L.sum(),chi=self.chi.sum(),penalty=self.penalty,nvisit=c.n,nccd=len(self.L),
                polynomial=self.a.score.sum(),dL=self.L.sum()-self.a.score.sum(),step=result.nfev,status=result.status,
                grad=result.optimality,verify=err,mass=self.mass,F=f,m1=(1.-f)*self.mass,m2=f*self.mass,
                flux=r,ratio=r/(1.-r),plx=z[4],color=z[5],period=self.orbit[0],ecc=self.orbit[1],
                depth=self.xyz[2]/self.arc.plx,rv=self.v[2]*4.74047/self.arc.plx,sep=sep,pa=np.degrees(np.arctan2(E,N))%360.,
                E=E,N=N,pmE=V,pmN=U,area=N*V-E*U,baryE=pm[0],baryN=pm[1],bad=sum(self.amp<=0.),
                maxd=max(abs(self.dx-self.c.r)),rmsd=np.std(self.dx-self.c.r),pmax=max(abs(self.B-self.c.s)))
def run_direct(tag,code,depth,run,form='base'):
    d=Detector(code,form)
    z=Depth(d.arc,depth).fit()
    start=d.nominal(z.x)
    start[5]*=run
    if not run:start[5]=.0
    if run<0:start[7]=min(1.1,depth+.17)
    p=d.fit(start)
    h=d.info(p)
    row=dict(tag=tag,code=code,form=form,from_depth=depth,run=run,**h)
    print(code,depth,run,*[round(h[k],5)for k in ('status','loss','dL','mass','period','F','ecc','ratio','sep','baryE','baryN','rmsd','verify')],flush=True)
    base=WIN/tag;base.mkdir(exist_ok=True)
    stem=code+'_'+form+'_'+str(depth)+'_'+str(run)
    save(base/f'search_{stem}.csv',[row])
    np.savez_compressed(base/f'solution_{stem}.npz',p=p.x,x=z.x,orbit=d.orbit,H=d.J.T@d.J,amp=d.amp,score=d.L,chi=d.chi,ids=d.q.tid)
if __name__=='__main__':
    tag,codes,depths,runs=sys.argv[1:5]
    a=list(product(codes.split(','),map(float,depths.split(',')),map(int,runs.split(','))))
    run_direct(tag,*a[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])

