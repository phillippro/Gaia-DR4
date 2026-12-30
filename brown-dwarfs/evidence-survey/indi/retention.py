"""Dynamical sensitivity of a resolved Ba/Bb satellite search.

Treat fitted ellipses as osculating Jacobi orbits at J2017.5. For each
one-orbit hypothesis apply the same finite test to posterior, prior and
no-satellite posterior binaries with independent prior inner orbits.
The last ensemble is diagnostic only. For posterior draws also check how
well Kepler superposition approximates the observed arcs. This is not an
interacting orbit fit. Time is in Julian days, length in AU, mass in MJ.
"""
from bridge import *
import rebound,time
G=(T/Y)**2/J
codes=['posterior','prior','binary']
def elems(beta):
    a,b,c,d=beta
    # Columns contain projected unit vectors scaled by the apparent axis.
    u,v=np.arctan2(c-b,a+d),np.arctan2(c+b,a-d)
    return np.array([.5*(u+v),.5*(u-v)])
def plane(c,om,w):
    g,f=np.cos(w),np.sin(w);co,so=np.cos(om),np.sin(om)
    return np.array([[co*g-so*c*f,-co*f-so*c*g],[so*g+co*c*f,-so*f+co*c*g]])
def sample(key,rep,j,family,start,n,k):
    assert j in (1,2)
    # Distinct, scrambled low-discrepancy draws in every component, repeat
    # and prior ensemble. Start offset is a block within a single stream.
    u=qmc.Sobol(17,scramble=True,seed=seed(f'{key}_{rep}_{j}_{family}_{k}'))
    if start:u.fast_forward(start)
    z=u.random(n)
    if family!='prior':
        which=j if family=='posterior' else 0
        _,b=readfit(key,rep,which)
        w=b['w']*mask(b['p'],b['meta'],which,'physical')
        cdf=np.cumsum(w/w.sum());cdf[-1]=1.
    left,right=window(key);h=13+7*(j-1)
    for i,t in enumerate(z):
        if family=='prior':
            P,e,phi,lq=lo+(hi-lo)*t[:4];P=np.exp(P)*Y
            mt=J*.075*(.16/.075)**t[4];q=np.exp(lq)
            ma,mb=mt/(1.+q),mt*q/(1.+q)
            ci,om,peri=2.*t[5]-1.,T*t[6],T*t[7]
            x=m=None;loc=-1
        else:
            loc=np.searchsorted(cdf,t[0]);x=b['p'][loc];m=b['meta'][loc]
            ma,mb=m[4:6];P,e,phi=Y*np.exp(x[0]),x[1],x[2];ci=m[11]
            om,peri=elems(m[-4:])
            np.testing.assert_allclose(plane(ci,om,peri)*m[10],m[-4:].reshape(2,2),atol=1.e-8,rtol=0.)
        if family=='posterior':
            p,f,l,_,cosi,node,arg=x[h:h+7]
            frac=m[7+j]
        else:
            p=left*(right/left)**t[8];f=.6*t[9];l=t[10]
            frac=.001*(1./.011)**t[11];cosi=2.*t[12]-1.
            node,arg=T*t[13],T*t[14]
        # Reflection symmetries leave two distinct mutual inclinations.
        flip=int(t[15]>.5)
        node+=flip*np.pi;arg+=flip*np.pi
        c=ci*cosi+np.sqrt((1.-ci**2)*(1.-cosi**2))*np.cos(node-om)
        a=dict(P=P,ebin=e,mean=phi,c=ci,node0=om,peri=peri,ma=ma,mb=mb,p=p,e=f,
               phase=l,frac=frac,ci=cosi,node=node,omega=arg,cosmut=c,flip=flip,sample=loc)
        yield a,x,m
def setup(a,j,eps=1.e-9):
    s=rebound.Simulation()
    s.G=G;s.integrator='ias15';s.ri_ias15.epsilon=eps
    mh,mo=(a['ma'],a['mb']) if j==1 else (a['mb'],a['ma'])
    s.add(m=mh*(1.-a['frac']))
    # The fitted small orbit describes the host's reflex displacement.
    s.add(m=mh*a['frac'],P=a['p'],e=a['e'],inc=np.arccos(a['ci']),
          Omega=a['node'],omega=a['omega']+np.pi,M=T*a['phase'])
    # The third particle orbits the inner barycentre. Positive fitted
    # wide separation is always the centre of Bb minus the centre of Ba.
    s.add(m=mo,P=a['P'],e=a['ebin'],inc=np.arccos(a['c']),
          Omega=a['node0'],omega=a['peri']+np.pi*(j-1),M=T*a['mean'])
    s.move_to_com()
    ai,ab=[o.a for o in s.orbits()]
    s.exit_min_distance=.00105;s.exit_max_distance=20.*ab
    return s,ai,ab
def position(s,j):
    a,b,c=s.particles
    return np.array([[a.x,a.y],[c.x,c.y]])[::1 if j==1 else -1]
def compare_ellipse(a,m,j,t):
    # Independent analytic Ba and Bb positions, excluding the frame.
    out=(np.c_[orbit(t,a['P'],a['ebin'],a['mean'])[0],orbit(t,a['P'],a['ebin'],a['mean'])[1]]@m[-4:].reshape(2,2).T)
    f=a['mb']/(a['ma']+a['mb'])
    r=out[:,None,:]*np.array([-f,1.-f])[None,:,None]
    i=np.column_stack(orbit(t,a['p'],a['e'],a['phase']))@plane(a['ci'],a['node'],a['omega']).T
    r[:,j-1]+=m[11+j]*i
    return r
def grid(d,order):
    # Image positions are averaged over their exposure. The wide orbit's
    # tiny smearing is ignored only in the reference model.
    z,w=np.polynomial.legendre.leggauss(order)
    times=[];where=[];weights=[]
    for i,(t,h,width) in enumerate(d[:,[0,7,8]]):
        if h>=4:continue
        if width>0.:
            times.extend(t+z*width/2.);where.extend([i]*order);weights.extend(w*.5)
        else:
            times.append(t);where.append(i);weights.append(1.)
    times,k=np.unique(times,return_inverse=True)
    return times,k,np.array(where),np.array(weights)
def distortion(s,d,quad,a,x,m,j,details=False):
    times,k,where,w=quad
    r=np.zeros((len(times),2,2))
    for b in [np.where(times>=0.)[0],np.where(times<0.)[0][::-1]]:
        h=s.copy()
        try:
            for i in b:
                h.integrate(float(times[i]))
                r[i]=position(h,j)*m[14]
        except (rebound.Escape,rebound.Encounter):
            return dict(arc_ok=0)
    coord=np.zeros((len(d),2,2))
    np.add.at(coord,where,w[:,None,None]*r[k])
    h=d[:,7]
    u=np.zeros((len(h),2))
    for k in [0,1]:u[h==k]=coord[h==k,k]
    ix=(h>=2)&(h<4)
    u[ix]=coord[ix,1]-coord[ix,0]
    H,y=design(d,x,j);b=m[18:]
    r0=y-H@b
    dz=(d[:,9]*(d[:,1]*u[:,0]+d[:,2]*u[:,1])-(d[:,3]-y+H[:,7:]@b[7:]))
    L=np.linalg.cholesky(errors(d,x[4:8]))
    w0,w1=solve_triangular(L,np.c_[r0,dz],lower=True).T
    Q=np.linalg.qr(solve_triangular(L,H,lower=True))[0]
    def orth(w,k):return w-Q[:,:k]@(Q[:,:k].T@w)
    r,t=orth(w0,6),orth(w1,6)
    ll=r@t-.5*(t@t)
    if details:return dict(arc_ok=1,dz=dz,delta_log=ll,w0=w0,w1=w1,Q=Q)
    return dict(arc_ok=1,delta_log=ll,weighted=np.linalg.norm(t),refit11=np.linalg.norm(orth(w1,11)),
                maxAL=max(abs(dz[h<2])),maxrel=max(abs(dz[ix])),rmsAL=np.sqrt(np.mean(dz[h<2]**2)))
def test(s,ai,ab,years):
    # Sample every ~2 years or at least 6 times over one outer period.
    p=s.orbits()[1].P;count=int(np.ceil(years*Y/min(2.*Y,p/6.)))
    E0=s.energy();L0=np.array(s.angular_momentum())
    result=dict(keep=1,status='pass',elapsed=years,da=0.,db=0.,emax=0.,de=0.,dl=0.)
    for direction in [1.,-1.]:
        h=s.copy()
        for t in direction*np.linspace(years*Y/count,years*Y,count):
            try:h.integrate(t)
            except rebound.Escape:reason='escape'
            except rebound.Encounter:reason='encounter'
            else:
                i,b=h.orbits()
                result.update(da=max(result['da'],abs(i.a/ai-1.)),db=max(result['db'],abs(b.a/ab-1.)),
                    emax=max(i.e,result['emax']),de=max(result['de'],abs(h.energy()/E0-1.)),
                    dl=max(result['dl'],np.linalg.norm(np.array(h.angular_momentum())-L0)/np.linalg.norm(L0)))
                if i.a<0. or b.a<0. or i.e>=1. or b.e>=1.:reason='unbound'
                elif result['da']>.2 or result['db']>.2:reason='axis'
                elif i.a*(1.-i.e)<.00105:reason='peri'
                else:continue
            result.update(status=reason,elapsed=h.t/Y,keep=0)
            return result
    return result
def run(it,key,n,years,replicas,blocks,check=False):
    rep,r=divmod(it%(replicas*2*blocks),2*blocks)
    j,block=divmod(r,blocks);j+=1
    print(it,key,j,rep,block,flush=True)
    d=data(key);quad=grid(d,3)
    z=[];tic=time.time()
    for family in codes:
        for i,(a,x,m) in enumerate(sample(key,rep,j,family,block*n,n,0)):
            s,ai,ab=setup(a,j)
            b=dict(case=key,model=j,rep=rep,ensemble=family,block=block,years=years,i=i,ai=ai,ab=ab,
                periratio=ai/(ab*(1.-a['ebin'])),**a)
            if family=='posterior':
                p=position(s,j)*m[14]
                er=np.max(abs(p-compare_ellipse(a,m,j,np.array([0.]))[0]))
                assert er<2.e-8,(er,p,a)
                b.update(first=er,**distortion(s,d,quad,a,x,m,j))
            q=test(s,ai,ab,years);b.update(q)
            if check:
                ref,la,lb=setup(a,j,2.e-11)
                k=test(ref,la,lb,years)
                b['same']=int(k['keep']==q['keep'])
                if family=='posterior':
                    u=distortion(ref,d,grid(d,7),a,x,m,j)
                    if b['arc_ok'] and u['arc_ok']:b['arc_err']=abs(u['weighted']-b['weighted'])
            z.append(b)
            if i%16==15:print(family,i+1,round(time.time()-tic,2),flush=True)
    print('done',round(time.time()-tic,3),len(z),sum(q['keep'] for q in z),flush=True)
    if check:
        print('max',max(q.get('arc_err',0.) for q in z),max(q['de'] for q in z if q['keep']),sum(1-q['same'] for q in z))
        assert all(q.get('arc_err',0.)<.001 for q in z if q['keep'])
    save(('retcheck/' if check else 'retained/')+f'{key}_{years}_{it}',z)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],*map(int,sys.argv[3:]))
