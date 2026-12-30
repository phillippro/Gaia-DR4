"""Variable-projection Keplerian fit to A-only observables in the recovery experiment.
The six linear coefficients are allowed to vary independently as a conservative screen.
"""
import numpy as np
from joint import MJ,YR
def functions(t,x):
    f,ell,e=x.T
    M=2*np.pi*t[None,:]*f[:,None]+ell[:,None];r=e[:,None]
    E=M+.85*r*np.sign(np.sin(M))
    for _ in range(9):
        d=(E-r*np.sin(E)-M)/(1-r*np.cos(E));E-=d
        if np.max(abs(d))<1.e-10:break
    c=np.cos(E);s=np.sin(E);b=1./(1.-r*c)
    return c,s,b
def matrix(m,t,x):
    c,s,b=functions(t,x)
    i=m.ni;j=i+m.ng+m.nh
    T=np.zeros((len(x),m.N+1,6))
    u=c-x[:,2,None]
    T[:,0:2*i:2,0]=T[:,1:2*i:2,2]=u[:,:i]
    T[:,0:2*i:2,1]=T[:,1:2*i:2,3]=s[:,:i]
    for k,col in enumerate((m.d['s'],m.d['c'])):
        T[:,m.acol,2*k]=-u[:,i:j]*col
        T[:,m.acol,2*k+1]=-s[:,i:j]*col
    T[:,m.rcol.start:-1,4]=-c[:,j:]*b[:,j:]
    T[:,m.rcol.start:-1,5]=-s[:,j:]*b[:,j:]
    return T,(c,s,b)
def nonlinear(m,t,x,aux,a):
    c,s,b=aux
    i=m.ni;j=i+m.ng+m.nh
    # dE/dM = b, dE/de = b*sin(E)
    T=np.zeros((len(x),m.N+1,3))
    mu=np.zeros_like(c);extra=np.zeros_like(c)
    for k,col in enumerate((m.d['s'],m.d['c'])):
        p,q=a[:,2*k,None],a[:,2*k+1,None]
        df=(-s[:,:j]*p+c[:,:j]*q)*b[:,:j]
        T[:,k:2*i:2,0]=df[:,:i]*2*np.pi*t[:i]
        T[:,k:2*i:2,1]=df[:,:i]
        T[:,k:2*i:2,2]=df[:,:i]*s[:,:i]-p
        mu[:,i:j]-=df[:,i:]*col
        extra[:,i:j]+=p*col
    v=a[:,4,None];w=a[:,5,None]
    mu[:,j:]=(s[:,j:]*v-(c[:,j:]-x[:,2,None])*w)*b[:,j:]**3
    extra[:,j:]=-(c[:,j:]*v+s[:,j:]*w)*c[:,j:]*b[:,j:]**2
    T[:,2*i:-1,0]=mu[:,i:]*(2*np.pi*t[i:])
    T[:,2*i:-1,1]=mu[:,i:]
    T[:,2*i:-1,2]=mu[:,i:]*s[:,i:]+extra[:,i:]
    return T
def fitcoef(M,Y):
    Mt=M.transpose(0,2,1)
    R=Mt@M
    rhs=np.einsum('ijk,ik->ij',Mt,Y)
    inv=np.linalg.inv(R+1.e-11*np.eye(R.shape[1])*np.maximum(1.e-9,np.diagonal(R,axis1=1,axis2=2))[:,None,:])
    a=np.einsum('ijk,ik->ij',inv,rhs)
    return a,inv
def refine(m,H,w,f,capmass,fast=False):
    d=m.d;t=np.r_[d['ti'],d['tg'],d['tr']]-m.ref
    n=len(f);ind=np.arange(n)
    x=np.column_stack([f,np.zeros(n),np.zeros(n)])
    chi=np.full(n,np.inf)
    coefs=np.zeros((n,6))
    def get(x):
        T,aux=matrix(m,t,x)
        Q=H@T;a,R=fitcoef(Q,w)
        r=w-np.einsum('ijk,ik->ij',Q,a)
        return Q,a,R,r,np.sum(r*r,axis=1),aux
    # Coarse mean-anomaly starts, then damped Gauss-Newton with linear amplitudes profiled.
    for angle in [-1.,0.,np.pi/2,np.pi,3*np.pi/2]:
        u=x.copy()
        u[:,1]=max(0.,angle);u[:,2]=.01 if angle<0 else .34
        Q,a,R,r,c,aux=get(u)
        good=c<chi;chi[good]=c[good];x[good]=u[good];coefs[good]=a[good]
    proposed=x.copy()
    damping=np.full(n,.02)
    for step in range(4 if fast else 11):
        Q,a,R,r,c,aux=get(proposed)
        good=c<=chi+1.e-9
        chi[good]=c[good];x[good]=proposed[good];coefs[good]=a[good]
        damping=np.where(good,np.maximum(.0005,damping*.45),np.minimum(100.,damping*6.))
        # Use the gradient at accepted states. Shorten rejected steps on their own ray.
        active=good
        if not np.any(active):proposed=(proposed+x)/2.;continue
        J=H@nonlinear(m,t,proposed,aux,a)
        J-=Q@(R@(Q.transpose(0,2,1)@J))
        jt=J.transpose(0,2,1);JJ=jt@J
        norm=np.maximum(np.diagonal(JJ,axis1=1,axis2=2),[1.e3,1.e-5,1.e-3])
        G=np.linalg.inv(JJ+np.eye(3)*norm[:,None,:]*damping[:,None,None])
        u=np.einsum('ijk,ik->ij',jt,r)
        dv=np.einsum('ijk,ik->ij',G,u)
        lim=np.array([.23/np.ptp(t),.85,.20])
        trial=x+np.clip(dv,-lim,lim)
        flip=trial[:,2]<0.;trial[flip,1]+=np.pi;trial[flip,2]*=-1
        trial[:,2]=np.clip(trial[:,2],.001,.84)
        trial[:,0]=np.clip(trial[:,0],.001,.1)
        proposed=np.where(good[:,None],trial,.5*(proposed+x))
    # Convert the fitted cos(E)-e and sin(E) coefficient matrix to a sky semimajor axis.
    coef=coefs[:,:4].reshape(-1,2,2).copy()
    coef[:,:,1]/=np.sqrt(1.-x[:,2,None]**2)
    axis=np.linalg.svd(coef,compute_uv=False)[:,0]
    maxangular=capmass*(1./(x[:,0]*YR))**(2/3)
    coefs[:,:4]*=np.minimum(1.,maxangular/np.maximum(axis,1.e-12))[:,None]
    T,_=matrix(m,t,x)
    fit=np.einsum('ijk,ik->ij',T,coefs)
    return x,coefs,fit
def extrapolate(times,x,a):
    c,s,_=functions(times,x)
    return ((c-x[:,2,None])[:,:,None]*a[:,None,:4:2]+s[:,:,None]*a[:,None,1:4:2]).reshape(len(x),-1)
def derivative_check(m):
    t=np.r_[m.d['ti'],m.d['tg'],m.d['tr']]-m.ref
    x=np.array([[.010311,1.,.72],[.00456,2.,.2]])
    a=np.arange(12).reshape(2,6)+1.
    T,aux=matrix(m,t,x);J=nonlinear(m,t,x,aux,a)
    for i,p in enumerate([2.e-11,1.e-6,1.e-6]):
        z=p*np.eye(3)[i]
        d=(matrix(m,t,x+z)[0]-matrix(m,t,x-z)[0])/(2.*p)
        num=np.einsum('ijk,ik->ij',d,a)
        rel=np.linalg.norm(num-J[:,:,i])/np.linalg.norm(num)
        assert rel<1.e-5,(m.k,i,rel)
    assert np.allclose(extrapolate(t[:m.ni],x,a),np.einsum('ijk,ik->ij',T,a)[:,m.icol])

