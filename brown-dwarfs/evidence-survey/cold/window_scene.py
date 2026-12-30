"""Check a variable off-axis source in the along-scan samples themselves.

Fit the sampled line response, not a mathematical flux-weighted position.
Weights, effective shape, masks and jitter settings are held fixed within
a comparison. Every setting uses the images instead of appending them to
the catalogued fluxes and positions. Selected-frequency diagnostic only.
"""
from window_profile import *
from scipy.linalg import solve_triangular
from scipy.special import roots_legendre,logsumexp
from scipy.stats import qmc
def expand(x):
    return np.eye(int(max(x)))[x.astype(int)-1]
def weighted(y,w):
    return np.sum(y*w,axis=1)/np.sum(w,axis=1)
def odds(y,Q,scale):
    M=Q*scale
    D=np.eye(M.shape[1])+M.T@M
    z=M.T@y
    return .5*(z@np.linalg.solve(D,z)-np.linalg.slogdet(D)[1])
def linefit(q,field,tilt):
    kind=field.split('_')[0]
    w,b=calibrate(q,kind,tilt)
    J=np.c_[q.u,q.v,q.u*q.t/Y,q.v*q.t/Y,q.pf,q.c]
    # Centre the linear expansion on a six-parameter, zero-orbit fit.
    # ref = (position of first sample in the common tangent system)
    # y cancels from the array of pixel coordinates except for that fit.
    s=values(q.raw,'err')
    m=np.linalg.lstsq(J/s[:,None],q.y/s,rcond=None)[0]
    x=np.arange(12)[None,:]-(J@m-q.ref)[:,None]/q.width[:,None]
    assert np.max(abs(x-q.x-(q.y-J@m)[:,None]/q.width[:,None]))<1.e-8
    L,G=shape(x,w,b)
    B=bg(q.x,tilt)
    V=np.concatenate([L[:,:,None],B],axis=2)
    _,K,vs=linear(q.samples,V,1./q.sig)
    med=np.array([np.median(K[q.j==i,0])for i in q.j])
    assert min(med)>250. and max(med)<1400.
    return J,x,L,G,w,b,B,med
class Experiment:
    def __init__(self,name):
        tilt='tilt'in name
        band='all'
        for sub in ('odd','even','first','last'):
            if sub in name:band=sub
        mask=next((x for x in name.split('_')if x in ('flat','calm','omit','perp','pre','post','half1','half2','fov1','fov2')),'all')
        q=self.q=pack('w27','one',band,mask)
        J,x,L,G,w,b,B,med=linefit(q,name,tilt)
        self.x,self.w,self.b,self.L,self.med=x,w,b,L,med
        self.T=med[:,None]/q.sig
        self.U=np.linalg.qr(B/q.sig[:,:,None],mode='reduced')[0]
        h=self.remove(G*self.T/q.width[:,None])
        a=self.remove(L*self.T)
        raw=self.remove((q.samples-med[:,None]*L)/q.sig)
        self.phase=phase=np.column_stack([np.cos(T*q.t/PSTAR),np.sin(T*q.t/PSTAR)])
        # Jitter is correlated across all pixels from the same visit.
        # A low-rank transform whitens the samples in the span left
        # after removal of one sky level (optionally slope) per strip.
        js,jg=(1.,.014)
        if 'loose'in name:js,jg=2.,.03
        if 'tight'in name:js,jg=.30,.005
        if 'noextra'in name:js,jg=0.,0.
        self.R=np.zeros((len(q.i),12,2))
        for j in np.unique(q.i):
            u=q.i==j
            W=np.column_stack([(h[u]*js).ravel(),(a[u]*jg).ravel()])
            Q,r,F=np.linalg.svd(W,full_matrices=False)
            d=np.sqrt(np.maximum(0.,1.-(1.+r*r)**(-.5)))
            self.R[u]=(Q*d).reshape((-1,12,2))
        self.nvisit=len(q.scans)
        # Indicator matrix maps time-correlated errors to visit numbers.
        self.pick=np.vstack([np.flatnonzero(q.i==j)[0]if j in q.i else -1 for j in range(self.nvisit)]).ravel()
        self.starts=self.pick[self.pick>=0]
        self.index=np.searchsorted(self.starts,np.arange(len(h)),side='right')-1
        assert np.all(self.index==np.unique(q.i,return_inverse=True)[1])
        def design(v,m):
            return self.white((v[None,:,:]*m.T[:,:,None])).T
        a0=expand(q.j-1)
        cen=np.c_[J,a0]
        phot=a0
        # The common response is allowed separate DC offsets and widths
        # per AF strip, keeping both the brightness and position scale.
        v=1.e-3
        dw=(shape(x,w+v,b)[0]-shape(x,w-v,b)[0])*.5/v
        nuisance=[design(h,cen),design(a,phot),design(self.remove(dw*self.T),a0)]
        if 'field'in name:
            M=np.c_[expand(q.row),q.fov]
            nuisance.extend([design(h,M),design(a,M)])
        if 'flex'in name:
            # Odd residuals and orientation-dependent broadening.
            angle=np.arctan2(q.u,q.v)
            ss=np.column_stack([r(j*angle)for j in (2,4) for r in (np.sin,np.cos)])
            odd=np.column_stack([r(j*angle)for j in (3,5)for r in (np.sin,np.cos)])
            nuisance.extend([design(h,odd),design(a,ss),design(self.remove(dw*self.T),ss)])
        N=np.column_stack(nuisance)
        M,r,V=np.linalg.svd(N/np.maximum(1.e-12,np.linalg.norm(N,axis=0)),full_matrices=False)
        self.null=M[:,r>1.e-8]
        self.y=y=self.project(self.white(raw[None,:,:]))[0]
        self.D=D=self.project(np.c_[design(h,terms(q.t,q.u,q.v,PSTAR)),design(a,phase)].T).T
        H=np.linalg.inv(D.T@D)
        self.inv=H@D.T
        self.dgram=D.T@D
        beta=self.inv@y
        self.beta=beta
        # Internal non-linear injection. Do not refit a new PSF to the
        # injected data. Only the linear approximation is tested.
        true=np.array([1.3,-.6,.9,1.25,-.011,.005])
        exact=self.generate(true)
        recovered=self.inv@exact
        delta=exact-D@true
        assert max(abs(recovered[:4]-true[:4]))<.12 and max(abs(recovered[4:]-true[4:]))<.003
        bright=odds(y,D[:,4:],.02);dark=odds(y,D[:,:4],1.)
        free=odds(y,D,np.r_[np.ones(4),.02,.02])
        low=odds(y,D,np.r_[np.full(4,.10),.02,.02])
        gain=np.linalg.norm(np.linalg.qr(D)[0].T@y)**2
        light=np.linalg.norm(np.linalg.qr(D[:,4:])[0].T@y)**2
        rank=self.null.shape[1]
        dof=raw.size-len(q.i)*B.shape[2]-rank
        self.rec=dict(case=name,n_strip=len(h),n_scan=len(self.starts),rank=rank,dof=dof,chi_per_df=y@y/dof,
             jitter_s=js,jitter_g=jg,amp=spectral(beta[:4]),cE=beta[0],sE=beta[1],cN=beta[2],sN=beta[3],
             cG=beta[4],sG=beta[5],G=np.linalg.norm(beta[4:]),joint_gain=gain,photo_gain=light,
             free=free,sky=dark,photo=bright,free_after_photo=free-bright,small_after_photo=low-bright,
             injection=max(abs(recovered[:4]-true[:4])),injected_light=max(abs(recovered[4:]-true[4:])),
             remainder=np.linalg.norm(delta),projector=np.max(abs(self.null.T@self.y)))
        self.check_white(raw,h,a,js,jg)
    def remove(self,v):
        # Strip sky background is a linear nuisance on every window.
        A=self.U
        return v-np.einsum('njk,...nk->...nj',A,np.einsum('njk,...nj->...nk',A,v))
    def white(self,v):
        p=np.einsum('qij,ijk->qik',v,self.R)
        p=np.add.reduceat(p,self.starts,axis=1)
        z=v-np.einsum('qik,ijk->qij',p[:,self.index,:],self.R)
        return z.reshape((len(z),-1))
    def project(self,v):
        return v-(v@self.null)@self.null.T
    def check_white(self,raw,h,a,js,jg):
        # Compare the low-rank correlated-noise operation with dense solve.
        q=self.q;w=self.white(raw[None,:,:]).reshape(raw.shape)
        err=0.
        for j in np.unique(q.i)[::7]:
            z=q.i==j;g=raw[z].ravel();f=w[z].ravel()
            X=np.c_[h[z].ravel()*js,a[z].ravel()*jg]
            alt=g@np.linalg.solve(np.eye(len(g))+X@X.T,g)
            err=max(err,abs(alt-f@f))
        assert err<1.e-7
        self.rec.update(white_error=err)
    def generate(self,z):
        q=self.q
        off=terms(q.t,q.u,q.v,PSTAR)@z[:4]
        variation=self.phase@z[4:]
        new=shape(self.x-(off/q.width)[:,None],self.w,self.b)[0]
        raw=(new*(1.+variation[:,None])-self.L)*self.T
        return self.project(self.white(self.remove(raw)[None,:,:]))[0]
    def shifted(self,height):
        q=self.q
        d=(height[:,0,None]*q.u+height[:,1,None]*q.v)/q.width
        v=shape(self.x[None,:,:]-d[:,:,None],self.w,self.b)[0]*self.T
        v=self.remove(v)
        a=np.stack([self.white(v*m[None,:,None])for m in (np.ones(len(q.i)),*self.phase.T)],axis=1)
        return self.project(a)
    def bank(self,xy):
        H=[];z=[];resp=[];check=[]
        for i in range(0,len(xy),56):
            a=self.shifted(xy[i:i+56])
            H.append(a@a.transpose(0,2,1));z.append(a@self.y)
            resp.append(self.inv@a.transpose(0,2,1))
            if i==0:
                for v in a[:3]:
                    y=self.y;f=np.array([.015,.007,-.005])
                    change=.5*(y@y-np.sum((y-f@v)**2))
                    check.append(abs(change-(f@(v@y)-.5*f@(v@v.T)@f)))
        assert max(check)<1.e-7
        self.rec.update(check=max(check))
        return tuple(np.concatenate(g)for g in (H,z,resp))
def positions(steps,angles):
    # Midpoint rule for log separation, uniform position angle.
    r=.5*np.exp(np.log(800.)*(.5+np.arange(steps))/steps)
    a=T*(np.arange(angles)+.5)/angles
    z=np.repeat(r,angles)
    t=np.tile(a,steps)
    return z,t,np.column_stack([z*np.cos(t),z*np.sin(t)])
def execute(case,tag,steps,angles):
    t=monotonic()
    obj=Experiment(case)
    print(obj.rec,flush=True)
    sep,ang,xy=positions(steps,angles)
    h,x,a=obj.bank(xy)
    print(h.shape,x.shape,a.shape,monotonic()-t,flush=True)
    path=WIN/tag;path.mkdir(exist_ok=True)
    np.savez_compressed(path/f'coeff_{case}_{steps}.npz',h=h,x=x,response=a,d=sep,angle=ang,gram=obj.dgram,beta=obj.beta)
    vf.save(path/f'raw_{case}_{steps}.csv',[dict(**obj.rec,steps=steps,angles=angles)])
if __name__=='__main__':
    tag,cases,n,m=sys.argv[1:5]
    mode=cases.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    execute(mode,tag,int(n),int(m))
