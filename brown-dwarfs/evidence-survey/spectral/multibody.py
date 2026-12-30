"""Two-component Doppler check with matching absolute and relative astrometry.

C and E restrict the outer to 150–200 days. CC and EC add 60–120 days.
The circular fits have no separate periastron phase. Linear velocity
amplitudes include both quadratures, so phase and signs are free.
F uses a direct dark mass-fraction prior with the full 10–800 day range.
"""
import profile_orbit as main
from profile_orbit import *
import full_control as fc
from functools import lru_cache
from pathlib import Path
from scipy.special import ndtri
from scipy.linalg import solve_triangular
import ctypes as ct
tags=['C','E','CC','EC','F']
for body in ('fixed','joint','vel','longX','shortX','extX','extR'):
    for name in tags:cases[body+name]=cases[body]
@lru_cache(None)
def norm(k,j=0):
    return prior_norm(k,False,j) if k!='F' else 1.
@lru_cache(None)
def alt():
    a=ct.CDLL(str(D.parent/'lib'/'alternate_profile.so'))
    a.alt_profile.argtypes=[ptr,ptr,ct.c_int,ptr,ct.c_int,ptr,ptr,ptr]
    a.alt_profile.restype=ct.c_double
    return a.alt_profile
class Modified:
    def __init__(self,key,law,j):
        self.typ=next(t for t in tags if key.endswith(t) and key[:-len(t)] in ('fixed','joint','vel','longX','shortX','extX','extR','nl5X','nl5V'))
        tag=key[:-len(self.typ)]
        self.h=h=Shape(tag,law,j);self.retained=h.retained
        self.labels=h.labels[:-2]+['Pin','Kin','fin','minner','gx','gy','alphaInner']+h.labels[-2:]
        assert j in (2,3)
        self.fc=norm(self.typ);self.mult=len(self.typ)==2
        self.mask=np.array([i for i in range(h.dim) if i not in ((12,13) if self.typ[0]=='C' else ())])
        self.dim=len(self.mask)+3*self.mult
        self.evaluate=alt()
        self.shift=np.ascontiguousarray(np.r_[tags.index(self.typ)+1,self.fc,0.,0.,0.],dtype=float)
        self.norm=np.isin(self.mask,[0,1,4,5,6,7,8]+([] if self.typ=='F' else [14,15])+list(h.norm[9:]))
        if self.mult:self.norm=np.r_[self.norm,[False,True,True]]
        assert len(self.norm)==self.dim
    def transform(self,u):
        q=u.copy();q[self.norm]=ndtri(q[self.norm]);return q
    def unpack(self,x):
        t=np.zeros(self.h.dim);t[self.mask]=x[:len(self.mask)]
        if self.mult:self.shift[2:]=x[-3:]
        return t
    def invoke(self,x,out=None):
        h=self.h
        t=self.unpack(x);s=h.slopes(t)
        ans=self.evaluate(h.ptr,t.ctypes.data,h.flag,None if out is None else out.ctypes.data,
                     h.ngp,s.ctypes.data,h.packed_shape.ctypes.data,self.shift.ctypes.data)
        if out is not None:out[-2:]=s
        return ans
    def ll(self,x):
        r=self.invoke(x);return r if r>-1.e80 else -np.inf
    def call(self,x):
        y=np.zeros(len(self.labels));return self.invoke(x,y),y
    def noise_gls(self,x):
        return self.h.noise_gls(self.unpack(x))
def reference(m,X):
    # Full-covariance integration in data rather than coefficient space,
    # followed by the independent, vectorized sky solver.
    p=m.h;k=m.typ;kind='E' if k=='F' else k
    z,x=m.noise_gls(X)
    ts,V,S=p.rvb
    mt=p.wide[0]+.05*x[0];mb=p.wide[1]+8*x[1]
    depth=24.*np.tan(np.pi*(x[2]-.5));vz=.22*np.tan(np.pi*(x[3]-.5));f=mb/(mt*MJ)
    jac=np.log((24.*np.pi)*(.22*np.pi))+np.log1p((depth/24.)**2)+np.log1p((vz/.22)**2)
    jb=x[9]*200.;ja=30.*(1.e4/30.)**x[10]
    P,d=fc.period('broad',x[11]) if k=='F' else (150.*(200./150.)**x[11],0.)
    jac+=d;pin=60.*2.**X[-3] if m.mult else 0.
    v=np.array([[P,pin,.6*x[12],x[13],jb]])
    om=TAU*x[17];g=np.zeros((1,4))
    if k=='F':
        ci=2.*x[16]-1.
        q=.001*(1000./11.)**x[14]
        K=(mb/MJ*(P/YR)**2)**(1./3.)*q*TAU*AU/(P*86400.)*np.sqrt((1.-ci**2)/(1.-v[0,2]**2))
        g[0,:2]=K*np.array([np.cos(TAU*x[15]),np.sin(TAU*x[15])])
        y0=V-motion(ts-ts[0],v,g,np.array([ci]),np.array([om]),kind,True)[0]
        Lb=direct(y0,S,jb,p.noise)
    else:
        mat=rvdesign(ts-ts[0],v,kind)
        y,B,t=fc.reference(p,mat,x,jb)
        draw=np.r_[x[14:16],X[-2:]] if m.mult else x[14:16]
        g[0,:len(draw)]=np.linalg.solve(B[0].T,t[0]+draw)*np.repeat([250.,120.],2)[:len(draw)]
        frac=efrac(v,g,np.array([mb]),kind)[0]
        gamma=np.sqrt(1.-(11.*frac)**2)
        ci=(2.*x[16]-1.)*gamma;jac+=np.log(gamma/m.fc)
        Lb=y[0]
    rp=motion(z['t']-ts[0],v,g,np.array([ci]),np.array([om]),kind)[0]
    ra=np.zeros_like(rp);av=np.zeros(len(p.a))
    if p.A:
        i=x[-7:];period=p.intA[0]*(p.intA[1]/p.intA[0])**i[0];mass=.03*(13./.03)**i[1]
        u=np.r_[z['t'],p.a[:,0]]-P0
        e=.8*i[2];c=2*i[3]-1.;omega,w,l=TAU*i[4:]
        K=(mass/(mt*MJ-mb))*(mt-mb/MJ)**(1./3.)*(period/YR)**(2./3.)*TAU*AU/(period*86400.)*np.sqrt((1.-c*c)/(1.-e*e))
        a=np.array([[period,0.,e,l/TAU,0.]])
        h=np.array([[K*np.cos(w),-K*np.sin(w),0.,0.]])
        ra=motion(u,a,h,np.array([c]),np.array([omega]),'E')[0,:len(rp)]
        av=motion(u[len(rp):],a,h,np.array([c]),np.array([omega]),'E',True)[0]
    # Host-assignment tests apply only to the single dark-mass law.
    # Preserve the relative signal in every image. Absolute observations
    # of A and B and the two velocity series move independently.
    who=getattr(m,'assignment','BB')
    if who!='BB':assert k=='F' and not p.A
    if who[1]=='A':
        av=-motion(p.a[:,0]-ts[0],v,g,np.array([ci]),np.array([om]),kind,True)[0]
    def sky(delta,pl):
        n=z['N']
        y=as_obs(z,delta[None],rp[None]*pl,np.array([f]))[0]
        y[:n]+=pl*(1.-z['g'])*(z['v']*ra[:n]).sum(1)
        if who[0]=='A':y[:n]-=pl*(z['v']*rp[:n]).sum(1)
        y[n:]-=pl*ra[n:].ravel()
        return y
    st=np.r_[z['approx'],depth,vz,mt]
    a=taylor(z['T'],st[None])[0]
    theta=z['F']@z['W']@(z['y']-sky(a,st[4]))+z['chol']@x[4:9]
    state=np.r_[theta[:2]+z['sep'],theta[2:],depth,vz,mt]
    prof,log,elem=kepler(np.r_[z['t'],ts,p.a[:,0]],state[None]);prof=prof[0];n=len(rp)
    val=prof[:n,:2]-state[:2]-state[2:4]*z['T'][:,None]
    a=sky(val,state[4])
    L=np.linalg.cholesky(z['C'])
    Z=solve_triangular(L,z['L'],lower=True)
    d=solve_triangular(L,z['y']-z['H']@theta-a,lower=True)
    e=d-Z@np.linalg.lstsq(Z,d,rcond=None)[0]
    chi=e@e
    lpos=jac+z['constant']-.5*chi+.5*x[4:9]@x[4:9]+log[0]
    rb=V-motion(ts-ts[0],v,g,np.array([ci]),np.array([om]),kind,True)[0]
    if who[1]!='B':
        rb=V
        Lb=direct(V,S,jb,p.noise)
    corr=direct(rb-(1.-f)*prof[n:n+len(ts),2],S,jb,p.noise)-direct(rb,S,jb,p.noise)
    la=direct(p.a[:,1]-av+f*prof[n+len(ts):,2],p.a[:,2],ja,np.empty((len(p.a),0))) if len(p.a) else 0.
    return dict(chi=chi,ast=lpos,Lb=Lb,corr=corr,La=la,east=state[0],north=state[1],g0=g[0,0],g1=g[0,1],
                ciB=ci,plx=state[4],Pin=pin,gx=g[0,2],gy=g[0,3]),lpos+Lb+corr+la
def check():
    rng=np.random.default_rng(611053);rows=[]
    for tag in ['joint','fixed','vel']:
        for k in tags:
            for law in laws:
                for j in (2,3):
                    m=Modified(tag+k,law,j);err=[]
                    for i in range(1200):
                        x=m.transform(rng.uniform(.01,.99,m.dim))
                        a,y=m.call(x)
                        if a<-1.e80:continue
                        vals,b=reference(m,x)
                        rec=dict(zip(m.labels,y))
                        e=max(abs(a-b),max(abs(v-rec[key]) for key,v in vals.items()))
                        assert e<.00005,(tag,k,law,j,e,vals,rec,a,b)
                        assert np.isfinite(e) and rec['frac']+rec['fin']<=1./11.+1.e-8
                        err.append(e)
                        if len(err)==5:break
                    assert len(err)==5
                    z=abs(m.fc-norm(k,1));assert z<.001
                    rows.append(dict(case=tag+k,law=law,j=j,n=len(err),max_error=max(err),norm=m.fc,norm_difference=z))
            print(tag,k,max(r['max_error'] for r in rows),flush=True)
    bg.save(H/'check_multibody.csv',rows)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:
        main.Shape=Modified;main.slow=reference
        i=int(sys.argv[1]);opts=sys.argv[2].split(',');reps=int(sys.argv[4])
        t,l=divmod(i,len(laws));c,rep0=divmod(t,len(opts))
        for r in range(c*reps,(c+1)*reps):
            for j in [2,3]:main.trial(opts[rep0],laws[l],j,r,int(sys.argv[3]))

