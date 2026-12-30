"""Frozen independence proposal for a seven-coordinate A signal.

The grid and the conditional Gaussian only select proposals. The MH
correction uses their normalized density every time a point is moved.
Inclination and node have the original isotropic prior. Draws outside
the finite angular interval are rejected and are never clipped into it.
"""
from marginal import *
from scipy.ndimage import gaussian_filter
def grid_info(a,b,c,d,e,s):
    l=a+1./s**2;r=c+1./s**2
    det=l*r-b*b
    return .5*((r*d*d+l*e*e-2*b*d*e)/det-np.log(det*s**4))
class Pilot:
    def __init__(self,c,j,law,p,m,k,thin=0):
        assert j in (1,3)
        rng=np.random.default_rng(k)
        self.high=Anchored(c,j)
        self.model=Anchored(c+('-soph-trimS' if law!='none' else ''),j-1)
        self.base=np.ascontiguousarray(p.copy())
        self.b=np.ascontiguousarray(m[[36,37,38,39,40,61]])
        self.engine=fn('guide.so')
        self.calc=self.engine.star_rv;self.calc.argtypes=[d,ct.c_int,d,d,ct.c_int,d,d]
        self.calc.restype=None
        assert self.base.shape==(len(self.model.u),)
        self.i0,self.a,self.width=self.high.bound[0]
        assert self.i0==14 and self.b[0]>1.
        # Fix RV errors for proposing only. Vary pilot between replicates.
        add=.0033 if k%2 else .0045
        self.base[49:55]=[.12,add,1.12*add,.008,.008,.008]
        self.g0=1.e3*KV*T/(self.b[0]*Y**(2./3.))
        t,y,e,h=self.model.rv.T
        w=1./(e**2+self.base[49+h.astype(int)]**2)
        self.epoch=np.average(t,weights=w)
        nf=int(np.ceil(np.ptp(t)*(.1-1./300.)*(3 if thin else 11)))
        self.dims=(nf,4 if thin else 8,6 if thin else 14)
        self.edges=np.linspace(1./300.,.1,nf+1)
        self.step=self.edges[1]-self.edges[0]
        self.widths=np.log(self.edges[1:]/self.edges[:-1])
        self.baseweight=self.widths/(np.log(30.)*self.dims[1]*self.dims[2])
        off=rng.uniform(.17,.83,3)
        pilot=np.empty(np.prod(self.dims))
        for start in range(0,len(pilot),16384):
            ix=np.arange(start,min(len(pilot),start+16384))
            a,b,z=np.unravel_index(ix,self.dims)
            P=np.exp(-np.log(self.edges[a])-self.widths[a]*off[0])
            g=self.quad(np.c_[P,(b+off[1])*.80/self.dims[1],((z+off[2])/self.dims[2]-self.epoch/P)%1.])
            pilot[ix]=np.logaddexp(grid_info(*g,3.),grid_info(*g,9.))
        pri=self.baseweight[:,None,None]
        pilot=pilot.reshape(self.dims)
        level=.83 if k%3 else .68
        raw=pri*np.exp(np.minimum(level*pilot,38.))
        sh=gaussian_filter(raw,[.88,.5,.72],mode=('nearest','nearest','wrap'))
        spread=gaussian_filter(raw,[2.25,1.9,2.],mode=('nearest','nearest','wrap'))
        mass=.19*pri+.55*sh/sh.sum()+.26*spread/spread.sum()
        assert abs(mass.sum()-1.)<1.e-9
        self.pmax=float(mass.max())
        self.cd=np.cumsum(mass);self.cd[-1]=1.
        self.heat=mass/pri
        self.sizes=[(.48,1.,9.),(.29,.20,10.),(.13,0.,3.)]
        self.direct=.10
        assert abs(sum(x[0] for x in self.sizes)+self.direct-1.)<1.e-12
    def quad(self,orb):
        arr=np.ascontiguousarray(orb)
        q=np.empty((len(orb),5))
        self.calc(self.model.ptr,len(arr),self.base.ctypes.data,self.b.ctypes.data,0,arr.ctypes.data,q.ctypes.data)
        return q.T
    def moments(self,M):
        a,b,c,d,e=M
        for w,s,tau in self.sizes:
            l=s*a+tau**-2;r=s*c+tau**-2;v=s*b
            det=l*r-v*v
            yield (w,l,v,r,det,s*(r*d-v*e)/det,s*(l*e-v*d)/det)
    def draw(self,rng,n):
        U=rng.random((n,7))
        g=np.searchsorted(self.cd,rng.random(n))
        a,b,z=np.unravel_index(g,self.dims)
        P=np.exp(-np.log(self.edges[a])-self.widths[a]*U[:,0])
        f=(b+U[:,1])/self.dims[1]
        l=((z+U[:,2])/self.dims[2]-self.epoch/P)%1.
        U[:,0]=np.log(P/10.)/np.log(30.);U[:,1]=f;U[:,2]=l
        M=self.quad(np.c_[P,.8*f,l])
        base=self.g0*P**(-1./3.)*np.sqrt((1.-(2*U[:,4]-1)**2)/(1.-(.8*f)**2))
        g=rng.random(n);a,b=rng.standard_normal((2,n))
        edge=0.
        for w,h,v,r,det,x,y in self.moments(M):
            m=(g>=edge)&(g<edge+w)
            p=x+np.sqrt(r/det)*a
            q=y+(b-v*a/np.sqrt(det))/np.sqrt(r)
            # q = y + b/sqrt(r) - a*v/sqrt(det*r).
            K=np.hypot(p,q)
            U[m,3]=np.log(K[m]/(base[m]*self.a))/self.width
            U[m,6]=(np.arctan2(p[m],q[m])/T)%1.
            edge+=w
        return U
    def logq(self,U):
        # Density with respect to all seven uniform coordinates.
        assert np.all((U>=0.)&(U<=1.))
        f,e,l,w,i,no,u=U.T
        P=10.*30.**f
        m=np.minimum(np.maximum(np.floor((1./P-self.edges[0])/self.step).astype(int),0),self.dims[0]-1)
        a=np.minimum(np.floor(e*self.dims[1]).astype(int),self.dims[1]-1)
        b=np.floor(((l+self.epoch/P)%1.)*self.dims[2]).astype(int)%self.dims[2]
        M=self.quad(np.c_[P,.8*e,l])
        K=self.g0*P**(-1./3.)*np.sqrt((1.-(2*i-1)**2)/(1.-(.8*e)**2))*self.a*np.exp(w*self.width)
        p=K*np.sin(T*u);q=K*np.cos(T*u)
        density=np.zeros(len(P))
        for w,h,v,r,det,x,y in self.moments(M):
            c=p-x;z=q-y
            density+=w*np.sqrt(det)*np.exp(-.5*(h*c*c+2.*v*c*z+r*z*z))
        return np.log(self.heat[m,a,b]*(self.direct+K*K*self.width*density))
def pilot(c,j,r,law,thin):
    with np.load(sr.root(c,j-1,r%3)) as w:
        idx=np.argmax(w['w'])
        return Pilot(c,j,law,w['p'][idx],w['meta'][idx],int(sr.seed(c,j,r,127420)),thin)
def check(c,j,r,law,n):
    g=pilot(c,j,r,law,1);rng=np.random.default_rng(sr.seed(c,j,r,559839))
    terms=[]
    for start in range(0,n,8192):
        U=g.draw(rng,min(8192,n-start));valid=((U>=0.)&(U<=1.)).all(1)
        m=U[valid];norm=np.exp(-g.logq(m))
        F=np.zeros((len(U),11))
        F[valid]=np.c_[np.ones(len(m)),m,m[:,0]*m[:,2],np.sin(T*m[:,6]),np.cos(T*(m[:,6]+m[:,2]))]*norm[:,None]
        terms.append(F)
    A=np.vstack(terms);err=A.std(0)/np.sqrt(len(A))
    expect=np.r_[1.,np.full(7,.5),.25,0.,0.]
    z=(A.mean(0)-expect)/err
    print(c,j,r,law,n,g.pmax,z,flush=True)
    assert np.max(abs(z))<6.
    return [dict(case=c,j=j,r=r,law=law,n=n,i=i,mean=y,expected=b,se=e,z=v) for i,(y,b,e,v) in enumerate(zip(A.mean(0),expect,err,z))]
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    rows=check(hd.bases[i%2],1+2*(i//2%2),i%3,['none','bad200'][i//4],int(sys.argv[1]))
    write(out/('pilot_%d.csv'%i),rows)

