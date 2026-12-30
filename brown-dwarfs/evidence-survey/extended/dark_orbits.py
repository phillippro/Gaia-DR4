"""Bracket the fit attainable by a dark satellite near a selected peak.

At fixed period, eccentricity and phase the physical set of two by two
projection matrices with angular radius <=a is the operator norm ball.
Find an admissible orbit and a rigorous upper bound on the gain throughout
a small cell, then subdivide only as needed. All results use the independent
Gaia-only noise model, with its nuisance parameters and fixed mass scale.
"""
from envelope import *
from itertools import product
import time
from scipy.special import expit
vertices=np.array(list(product([-1.,1.],repeat=3)))
def norm1(Q):
    # Nuclear norm for the four entries in row-major order.
    x=Q*Q
    return np.sqrt(x.sum(axis=-1)+2.*abs(Q[...,0]*Q[...,3]-Q[...,1]*Q[...,2]))
def feasible(z,rad):
    u,w,v=np.linalg.svd(z.reshape(-1,2,2),full_matrices=False)
    return ((u*np.minimum(w,rad[:,None])[:,None])@v).reshape(-1,4)
def optimize(G,d,rad,n):
    # A nonconverged iterate is still a feasible orbit, and gives a
    # valid dual bound. Convergence affects only the enclosure width.
    b=G.transpose(0,2,1)@d;A=G.transpose(0,2,1)@G
    h=np.linalg.eigvalsh(A)[:,-1,None]
    assert h.min()>0.
    r=np.zeros_like(b);x=r.copy()
    for i in range(n):
        v=feasible(x+(b-np.einsum('ijk,ik->ij',A,x))/h,rad)
        x=v+(v-r)*(i/(i+3.));r=v
    sig=(G@r[:,:,None])[...,0]
    b=b-np.einsum('ijk,ik->ij',A,r)
    s=(sig*sig).sum(1)
    lower=2.*sig@d-s
    upper=2.*rad*norm1(b)+s
    assert np.all(upper>=lower-1.e-7)
    return sig,r,lower,upper
class Problem:
    def __init__(self,a,r,cap):
        h=a.masks[1]
        self.u=a.u[h];self.v=a.v[h];self.H=a.H[:,h]
        t=a.t[h];self.ref=(t.min()+t.max())/2.;self.t=t-self.ref;self.d=a.y
        self.scale0=cap*a.pi*(a.MB/ll.J/ll.Y**2)**(1./3.)
        self.cap=cap
        self.f=1./float(r['period']);self.span=np.ptp(t);self.half=.5/self.span
        self.observed=float(r['delta'])
        self.best=0.;self.orbit=None;self.total=0;self.hist=[]
    def coordinates(self,x):
        f,e,m=np.moveaxis(x,-1,0)
        M=(m[...,None]+2.*np.pi*f[...,None]*self.t+np.pi)%(2.*np.pi)-np.pi
        e=e[...,None]
        E=M+.85*e*np.sign(np.sin(M))
        for _ in range(12):
            delta=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
            E-=delta
            if np.max(abs(delta))<2.e-13:break
        assert np.max(abs(E-e*np.sin(E)-M))<2.e-11
        z=np.cos(E)-e;w=np.sqrt(1.-e*e)*np.sin(E)
        return np.stack([self.u*z,self.u*w,self.v*z,self.v*w],axis=-1)
    def radius(self,f):return self.scale0*f**(-2./3.)
    def check(self,x,T,gain):
        # Recover physical orientation and recompute the sky from the two
        # rotation angles, without the linear matrix construction.
        U,s,V=np.linalg.svd(T.reshape(2,2))
        a=np.linalg.det(U);b=np.linalg.det(V)
        U[:,1]*=a;V[1]*=b
        cosi=a*b*s[1]/s[0]
        ang=np.arctan2(U[1,0],U[0,0]);w=np.arctan2(V[1,0],V[0,0])
        M=x[2]+2*np.pi*x[0]*self.t
        E=(M+np.pi)%(2.*np.pi)-np.pi;K=E.copy()
        for _ in range(20):E-=(E-x[1]*np.sin(E)-K)/(1.-x[1]*np.cos(E))
        r=np.cos(E)-x[1];t=np.sqrt(1.-x[1]**2)*np.sin(E)
        u=np.cos(w)*r-np.sin(w)*t;v=cosi*(np.sin(w)*r+np.cos(w)*t)
        y=s[0]*((np.cos(ang)*u-np.sin(ang)*v)*self.u+(np.sin(ang)*u+np.cos(ang)*v)*self.v)
        delta=self.d@(self.d)-np.linalg.norm(self.d-self.H@y)**2
        assert abs(delta-gain)<1.e-6 and s[0]<=self.radius(x[0])+1.e-7
        return dict(lower=delta,amplitude=s[0],q=self.cap*s[0]/self.radius(x[0]),period_fit=1./x[0],e=x[1],
           phase=(x[2]/(2*np.pi)-x[0]*self.ref)%1.,cosi=cosi,angle=ang,peri=w)
    def bounds(self,x,step):
        self.total+=len(x)
        G=self.H@self.coordinates(x)
        sig,matrix,lower,dual=optimize(G,self.d,self.radius(x[:,0]),30)
        imax=lower.argmax()
        if lower[imax]>self.best:
            self.best=lower[imax]
            self.orbit=self.check(x[imax],matrix[imax],self.best)
        # -|y|^2 <= |s|^2-2 s.y for any s. Use the feasible central
        # solution for s at every point in the box, then bound the
        # remaining linear expression using vertex interpolation.
        k=(self.d-sig)@self.H
        xx=x[:,None]+step*vertices[None]
        coef=self.coordinates(xx)
        grid=norm1(np.einsum('bvij,bi->bvj',coef,k)).max(axis=1)
        top=x[:,1]+step[1]
        D=1.-top;beta=np.sqrt(1.-top**2)
        E2=(1.+2.*top)/beta**2+(2./beta+top/beta**2)/D+1./beta**3
        # The eccentric offset is linear in e, so it adds no remainder.
        g=abs(k)*np.hypot(self.u,self.v)
        f,m=step[0],step[2]
        extra=.5*((m*m/D**2+step[1]**2*E2)*g.sum(1)+(2*np.pi*f)**2/D**2*(g@(self.t**2)))
        high=np.sum(sig*sig,axis=1)+2.*self.radius(x[:,0]-f)*(grid+extra+1.e-9)
        assert np.min(high-dual)>-1.e-6
        return high
    def cover(self,width,depth=6,budget=470000,target=1.):
        # Disjoint interiors cover the full range, including the two
        # endpoints e=0 and .8 and the complete phase seam.
        centers=np.array([self.f,.4,np.pi]);radii=np.array([self.half*width,.4,np.pi])
        count=[4 if width else 1,5,16];step=radii/np.array(count)
        boxes=centers-radii+step*(2.*np.indices(count).reshape(3,-1).T+1.)
        inactive=0.;children=vertices if width else vertices[:4]*np.array([0.,1.,1.])
        for dep in range(depth+1):
            high=np.concatenate([self.bounds(boxes[i:i+128],step) for i in range(0,len(boxes),128)])
            global_top=max(inactive,high.max());assert global_top>=self.best-1.e-6
            # The objective here is to test attainability of the observed
            # gain. Do not interpret an explicit fit as a detection.
            keep=high>=self.observed*target-1.e-7
            self.hist.append((dep,len(boxes),int(keep.sum()),self.best,global_top))
            if not keep.all():inactive=max(inactive,high[~keep].max())
            if not keep.any() or self.best>=self.observed or self.total+keep.sum()*len(children)>budget:break
            step*=.5;boxes=(boxes[keep,None]+children[None]*step).reshape(-1,3)
        return dict(**self.orbit,upper=global_top,n=self.total,depth=dep,active=int(keep.sum()),
              confirmed=int(self.best>=self.observed),cannot=int(global_top<self.observed-1.e-7))
def run(k,precision,setting,cap):
    cases=ll.read(geo.R/('limits_'+k+'.csv'))
    a=geo.Dual(k,setting)
    table=[]
    level=sys.argv[6] if len(sys.argv)>6 else 'base'
    scale=a.MB
    if level.startswith('scale'):
        scale=float(level[5:].rstrip('T'))
        a.MB=scale
    assert level in ('base','tight','scale80','scale80T')
    threshold=.925 if level=='tight' else .99 if level.endswith('T') else 1.
    for row in cases:
        if row['body']!='B' or row['setting']!=setting or row['source']!='max':continue
        for width in (0,1):
            p=Problem(a,row,cap)
            tic=time.time()
            result=p.cover(width,precision,850000,threshold)
            z=dict(sample=sample,key=k,setting=setting,period=row['period'],delta=row['delta'],host=a.MB,
                  label=level,threshold=threshold,
                  cap=cap,width=width,seconds=time.time()-tic,**result)
            print(k,width,p.hist,flush=True)
            table.append(z)
    assert len(table)==2
    ll.write(geo.R/('dark_'+('' if level=='base' else level+'_')+k+'_'+setting+'_'+str(round(1000.*cap))+'.csv'),table)
if __name__=='__main__':
    _,_,ids,prec,settings,cap=sys.argv[:6]
    targets=ids.split(',');i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    run(targets[i%len(targets)],int(prec),settings.split(',')[i//len(targets)],float(cap))
