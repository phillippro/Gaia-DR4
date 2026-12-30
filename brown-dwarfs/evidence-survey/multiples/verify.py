"""Independent dense likelihood and deterministic integration checks."""
from projected import *
from scipy.special import logsumexp
from scipy.linalg import block_diag
from scipy.stats import qmc,norm
def epoch(t,P,e,phi):
    m=(phi+TAU*t/P+np.pi)%TAU-np.pi
    E=m.copy()
    for _ in range(25):
        E-=(E-e*np.sin(E)-m)/(1.-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-m))<3e-12
    b=np.sqrt(1-e*e)
    z=np.array([np.cos(E)-e,b*np.sin(E)])
    d=KMS*TAU/P*np.array([-np.sin(E),b*np.cos(E)])/(1-e*np.cos(E))
    return z,d
def trial(t,k,p,ir=False):
    i=16+8*k;P,e,l,c,o,w,q=p[i:i+7]
    if P==0:return np.zeros((3,len(t)))
    a=(p[5+k]*(1+q)*(P/Y)**2)**(1./3.)
    z,d=epoch(t,P,e,l)
    rot=lambda h:np.array([[np.cos(h),-np.sin(h)],[np.sin(h),np.cos(h)]])
    flux=p[13+int(ir)] if k else 0.
    beta=q**flux/(1.+q**flux) if flux>0. else 0.
    pos=a*(q/(1+q)-beta)*(rot(o)@np.diag([1.,c])@rot(w)@z)
    v=a*q/(1+q)*np.sqrt(1-c*c)*(rot(w)@d)[1]
    return np.vstack([pos,v])
def dense(m,p,fixline=False):
    y=[];X=[];V=[]
    s=(1-p[7]**2)**1.5
    a,b=p[5]*(1+p[22]),p[6]*(1+p[30])
    for k,g in enumerate(m.dat):
        u,v,t=(g[c] for c in ('u','v','t'))
        x=np.zeros((len(u),15))
        if k!=1:x[:,:5]=g['X']*(1. if k==0 else -1.)
        if k!=0:x[:,5:10]=g['X']
        if k!=1:
            e,_=epoch(t,p[2],p[4],-TAU*p[3]/p[2])
            x[:,10:14]=np.column_stack([e[0]*u,e[1]*u,e[0]*v,e[1]*v])*(1. if k==0 else -p[8])
        r0=trial(t,0,p);r1=trial(t,1,p,k==2)
        ang=[r0,r1,r1-r0][k]
        x[:,-1]=u*ang[0]+v*ang[1]+g['pf']
        y.append(g['y']-[b,-a,-a-b][k]*s*g['acc'])
        X.append(x);V.append(g['V']+g['J']*(p[k]**2 if k<2 else 0.))
    y=np.concatenate(y);X=np.vstack(X);V=block_diag(*V)
    if m.tag in paircov.TAGS:
        H=paircov.Vab(m,p);na,nb=H.shape
        V[:na,na:na+nb]=H;V[na:na+nb,:na]=H.T
    L=np.linalg.cholesky(V)
    Y=solve_triangular(L,y,lower=True);D=solve_triangular(L,X,lower=True)
    Q,R0=np.linalg.qr(D)
    par=np.linalg.solve(R0,Q.T@Y)
    cov=np.linalg.inv(D.T@D)
    res=Y-D@par
    chi=res@res
    ell=-.5*(chi+(len(y)-15)*np.log(TAU))-np.log(np.diag(L)).sum()-np.log(np.abs(np.diag(R0))).sum()
    return ell,par,cov,chi
def nodes(g):
    # Recover the line of sight from singular values, not the C++ formula.
    v=g[:,:4].reshape(-1,2,2)
    _,s,r=np.linalg.svd(v)
    d=(s[:,0]**2-s[:,1]**2)**.5
    h=r[:,1,:]*d[:,None];p=h[0]
    anchor=1 if abs(p[1])>abs(p[0]) else 0
    h*=np.sign(h[:,anchor])[:,None]*(-1. if anchor else 1.)
    k=h[:,0]*p[0]+h[:,1]*p[1]
    if np.any(k<0):h[k<0]*=-1.
    return h/g[:,4,None]
def rv(m,p,beta,cov,sob=None):
    if not m.rv:return 0.
    # Use a symmetric root of the transformed normal via upper Cholesky
    # of the precision, matching the cubature orientation by construction.
    root=np.linalg.inv(np.linalg.cholesky(np.linalg.inv(cov[10:,10:])).T)
    if sob is None:
        from itertools import product
        z=np.vstack([np.zeros(5),np.eye(5)*np.sqrt(7),-np.eye(5)*np.sqrt(7),np.array(list(product([-1.,1.],repeat=5)))*np.sqrt(7./5.)])
        wt=np.r_[2/7,np.ones(10)/49,np.ones(32)*25/49/32]
        assert np.max(abs((z.T*wt)@z-np.eye(5)))<1e-10
        assert np.max(abs((z.T**2*wt)@z**2-1-2*np.eye(5)))<1e-10
    else:z=sob;wt=np.ones(len(z))/len(z)
    def response(zz):return p[9]*nodes(np.r_[beta[None,10:],beta[None,10:]+zz@root.T])[1:]
    ls=[];obs=[]
    for i,a in enumerate(m.rv):
        t,y,v=a.T
        _,dr=epoch(t,p[2],p[4],-TAU*p[3]/p[2])
        y=y-trial(t,0,p)[2]
        w=1./(v+p[10+int(i==2)]**2)
        obs.append((y-np.average(y,weights=w),dr-np.average(dr,axis=1,weights=w)[:,None],w))
    for sign in (1.,-1.):
        centre=np.zeros(5)
        for it in range(2):
            a=response(centre+np.vstack([np.zeros(5),np.eye(5)*.002,-np.eye(5)*.002]))
            grad=(a[1:6]-a[6:])/.004;v0=a[0]-centre@grad
            X=[np.eye(5)];r=[np.zeros(5)]
            for y,d,w in obs:
                X.append(np.sqrt(w)[:,None]*sign*(grad@d).T)
                r.append((y-sign*v0@d)*np.sqrt(w))
            A=np.vstack(X);centre=np.linalg.lstsq(A,np.concatenate(r),rcond=None)[0]
            U=np.linalg.cholesky(A.T@A).T
        v=centre+np.linalg.solve(U,z.T).T
        h=sign*response(v)
        val=np.log(.5*wt)-np.log(np.diag(U)).sum()+.5*np.sum(z*z-v*v,axis=1)
        for y,d,w in obs:
            val-=.5*((y[None]-h@d)**2@w+(len(y)-1)*np.log(TAU)+np.log(w.sum())-np.log(w).sum())
        ls.append(logsumexp(val))
    return logsumexp(ls)
def initial(m):
    x=m.transform(np.full(m.dim,.5))
    a=next(r for r in read(R/m.sys/'orbit.csv') if r['solution_type']=='Orbital')
    x[2:5]=[float(a[k]) for k in ('period','t_periastron','eccentricity')]
    if m.sys=='j1559':
        x[0]=.057
        for k,v in [('Kscale',1.29),('Jvis',1.4),('Jir',1.2)]:
            if k in m.names:x[m.names.index(k)]=v
    else:x[0]=.215
    return x
def check(short=False,paired=False):
    rng=np.random.default_rng(247062);out=[]
    for sys in NAMES:
        for tag in (paircov.TAGS if paired else ['full'] if short else ['full','gaia','strict','red','scan','freepi','lin','xcorr','visible','infra']):
            for j in ([0,3,4] if short else range(6)):
                m=Fit(sys,tag,j)
                for n in range(2 if short else 4):
                    x=m.transform(rng.uniform(size=m.dim))
                    if n<2:x[:5]=initial(m)[:5]
                    z,t=m.result(x)
                    p=m.par.copy()
                    ell,v,V,c=dense(m,p);L=rv(m,p,v,V)
                    R0=t[35:].reshape(5,5)
                    row=dict(pair=sys,tag=tag,model=j,test=n,ln=ell+L,sky=abs(ell-t[19]),rv=abs(L-t[6]),joint=abs(ell+L-z),
                             chi=abs(c-t[0]),beta=np.max(abs(t[20:35]-v)),cov=np.max(abs(R0@R0.T-V[10:,10:])),qmc='')
                    assert row['joint']<2.e-5 and row['chi']<4.e-5 and row['beta']<1.e-6 and row['cov']<1.e-6,row
                    if not n and j==0 and m.rv:
                        a=norm.ppf(qmc.Sobol(5,seed=233,scramble=True).random_base2(14))
                        row['qmc']=abs(rv(m,p,v,V,a)-L)
                        assert row['qmc']<.001,row
                    out.append(row)
    print('comparison',len(out),max(o['joint'] for o in out),max(o['qmc'] or 0 for o in out))
    if not short:save(R/('validation_paired.csv' if paired else 'validation.csv'),out)
if __name__=='__main__':
    import sys
    check(paired='paired' in sys.argv)
