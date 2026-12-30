"""Importance sampling for the two Gaia tracks, resolved imaging and B velocities.
A local acceleration expansion is used to *propose* position, velocity and parallax.
The weights evaluate a bound Kepler trajectory at every epoch in each draw.
"""
from rvpost import *
from scipy.linalg import block_diag,solve_triangular
from scipy.special import ndtri
from scipy.stats import qmc
import ctypes as ct,datetime
P0=2457936.875
CD=ct.CDLL(str(D.parent/'lib'/'cd.so'))
ptr=ct.c_void_p
CD.cd_propagate.argtypes=[ct.c_int,ct.c_int,ptr,ptr,ptr,ptr,ptr];CD.cd_propagate.restype=None
def kepler(t,x):
    t=np.ascontiguousarray(t-P0,dtype=np.float64);x=np.ascontiguousarray(x,dtype=np.float64)
    assert x.shape==(len(x),8)
    pred=np.zeros((len(x),len(t),3));logp=np.empty(len(x));m=np.zeros((len(x),2))
    CD.cd_propagate(len(x),len(t),t.ctypes.data,x.ctypes.data,pred.ctypes.data,logp.ctypes.data,m.ctypes.data)
    return pred,logp,m
def taylor(t,parameters):
    # Taylor expansion through snap of relative motion in angular units.
    x,y,vx,vy,pl,z,vz,m=parameters.T
    q=np.column_stack([x,y,pl*z]);v=np.column_stack([vx,vy,pl*vz])
    dot=lambda a,b:(a*b).sum(1)
    rr=dot(q,q);K=TAU**2*m*pl**3/rr**1.5
    D=dot(q,v)/rr;S=dot(v,v)/rr
    a=-K[:,None]*q
    j=-K[:,None]*(v-3*D[:,None]*q)
    sn=-K[:,None]*(a-6*D[:,None]*v+(15*D**2-3*(S-K))[:,None]*q)
    basis=np.column_stack([t**2/2.,t**3/6.,t**4/24.])
    return basis@np.stack([a[:,:2],j[:,:2],sn[:,:2]],axis=1)
def earlier():
    # Original Wahhaj et al. Table 3 and Bowler et al. Table 1 measurements.
    dates=['2009-01-06','2010-01-10','2018-01-30']
    xyz=np.array([[3172.,5.,244.13,.25],[3137.,5.,243.10,.25],[2925.,2.,241.07,.10]])
    t=np.array([(datetime.date.fromisoformat(d)-datetime.date(1858,11,17)).days+2400001. for d in dates])
    return t,xyz
def setups():
    # case, GRAVITY nights, independent floor, common offset SD, earlier imaging, grouped Gaia, massive A
    return [('gaia',[],0.,0.,False,False,False),('gaia_legacy',[],0.,0.,True,False,False),
        ('first',[0],.10,.15,True,False,False),('second',[1],.10,.15,True,False,False),
        ('formal',[0,1],0.,0.,True,False,False),('both',[0,1],.10,.15,True,False,False),
        ('noground',[0,1],.10,.15,False,False,False),('floor035',[0,1],.35,.15,True,False,False),
        ('floor1',[0,1],1.,.15,True,False,False),('floor3',[0,1],3.,.15,True,False,False),
        ('shared',[0,1],.10,1.,True,False,False),('groups',[0,1],.10,.15,True,True,False),
        ('mass',[0,1],.10,.15,True,False,True)]
def data(case,astrometry=None,visits=None):
    name,inds,extra,zero,legacy,grouped,massive=case
    with np.load(D/'astro'/'cd_astrometry.npz') as z:d=dict(z)
    if visits is not None:d.update(visits)
    if astrometry is not None:
        for key,val in astrometry.items():
            assert key in ('g_sig','g_jd','g_rho','g_xy') and d[key].shape==val.shape
            d[key]=val.copy()
    N=len(d['y']);g=d['body'];b=g.astype(bool)
    v=d['H'];sep=d['sep']
    # Local position and proper motion of A at pivot plus separate chromatic terms.
    L=np.c_[v[:,:4],v[:,4]*(1-g),v[:,4]*g]
    H=np.c_[v[:,:4]*g[:,None],d['p']]
    scales=np.where(b,2.5925060976461825,.038811744283836054)
    C=np.diag(scales**2)
    if grouped:
        for mask in (b,~b):
            # Gaia VOTable rows do not follow the chronological order.
            t=d['day'][mask];order=np.argsort(t,kind='stable')
            groups=np.empty(len(t),int)
            groups[order]=np.cumsum(np.r_[0,np.diff(t[order])>1.])
            assert np.all((groups[:,None]==groups)[abs(t[:,None]-t)<=1.])
            S=C[np.ix_(mask,mask)];C[np.ix_(mask,mask)]=.5*S+.5*np.diag(S)[:,None]*(groups[:,None]==groups)
    y=d['y'].copy();t=d['jd'].copy()
    positions=[];cv=[];Twide=[]
    if legacy:
        dates,X=earlier()
        for tm,(r,sr,q,st) in zip(dates,X):
            a=np.deg2rad(q);sa,ca=np.sin(a),np.cos(a)
            # Extra 3.5 mas and 0.4 deg follow Bowler et al.'s systematic-error analysis.
            B=np.array([[sa,ca],[ca,-sa]])
            cv.append(B@np.diag([sr*sr+3.5**2,r*r*np.deg2rad(np.hypot(st,.4))**2])@B.T)
            Twide.append(tm);positions.append(r*np.array([sa,ca]))
    for a in inds:
        Twide.append(d['g_jd'][a]);positions.append(d['g_xy'][a])
        e,f=d['g_sig'][a];ab=e*f*d['g_rho'][a]
        floor=extra if np.isscalar(extra) else extra[a]
        cv.append(np.array([[e*e+floor**2,ab],[ab,f*f+floor**2]]))
    if positions:
        n=len(Twide);Re=block_diag(*cv)
        if inds:Re[-2*len(inds):,-2*len(inds):]+=np.kron(np.ones((len(inds),len(inds))),np.eye(2)*zero**2)
        C=block_diag(C,Re)
        L=np.vstack([L,np.zeros((2*n,6))])
        t=np.r_[t,Twide];dt=(np.array(Twide)-P0)/YR
        B=np.tile(np.eye(2),(n,1))
        H=np.vstack([H,np.c_[B,np.repeat(dt,2)[:,None]*B,np.zeros(2*n)]])
        y=np.r_[y,(np.array(positions)-sep).ravel()]
    W=solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
    # Integrate six linear frame and colour nuisance parameters identically in all cases.
    Z,R=np.linalg.qr(W@L,mode='complete')
    Wp=Z[:,6:].T@W
    J=Wp@H
    V=np.linalg.inv(J.T@J);chol=np.linalg.cholesky(V);F=V@J.T
    G=Wp@y
    constant=-.5*np.linalg.slogdet(C)[1]-np.linalg.slogdet(R[:6])[1]+np.log(chol.diagonal()).sum()-.5*(len(y)-11)*np.log(TAU)
    # Fixed wide-state pivot for the proposal, not a prior.
    approx=np.r_[sep,[32.,-5.,44.65]]
    return dict(t=t,T=(t-P0)/YR,sep=sep,N=N,W=Wp,g=g,v=v[:,:2],J=J,G=G,F=F,chol=chol,constant=constant,
                y=y,C=C,H=H,L=L,approx=approx,idx=inds,legacy=legacy,massive=massive,grouped=grouped,raw=d)
def as_obs(z,m,reflex,frac):
    # m is the nonlinear part of the relative position beyond the initial tangent.
    # reflex is the dark-companion photocentre displacement of B, in mas.
    N=z['N'];c=z['g'][None,:]-frac[:,None]
    proj=lambda q:np.einsum('ijk,jk->ij',q,z['v'])
    G=proj(m[:,:N])*c+proj(reflex[:,:N])*z['g']
    return np.c_[G,(m[:,N:]+reflex[:,N:]).reshape(len(m),-1)]
def check_orbits():
    from scipy.integrate import solve_ivp
    a=np.array([[-2580,-1410,28,-3,44.65,9.,.07,.48]],float)
    t=np.array([2454410.,2457201.,P0,2459859.,2461080.]);y,L,M=kepler(t,a)
    assert L[0]>-1.e60
    p=a[0];r=np.r_[p[:2]/p[4],p[5],p[2:4]/p[4],p[6]]
    def func(t,x):return np.r_[x[3:],-TAU**2*p[7]*x[:3]/np.linalg.norm(x[:3])**3]
    q=[]
    for s in (t-P0)/YR:
        x=solve_ivp(func,[0.,s],r,rtol=1.e-12,atol=1.e-13,method='DOP853').y[:,-1]
        q.append(np.r_[x[:2]*p[4],x[-1]*AU/(86400.*YR)])
    delta=np.max(abs(y[0]-q),axis=0);assert delta.max()<1.e-6
    print('independent dynamics, largest component errors',delta,flush=True)
    return delta
def weights(z,u,rv,kind,verify=False):
    n=len(u);d=z['raw'];idx=z['idx'];Tt=z['T']
    p,coef=rv
    co=2.*u[:,9]-1.;omega=TAU*u[:,10]
    t=z['t'];N=z['N']
    # Gaussian mass constraints. The total mass is in solar units. MB includes any moon.
    M=(.48 if z['massive'] else .43)+.05*ndtri(u[:,0])
    mb=31.+8.*ndtri(u[:,1])
    if z['massive']:mb=37.+8.*ndtri(u[:,1])
    f=mb/(MJ*M)
    a=np.tan(np.pi*(u[:,2:4]-.5));depth=24.*a[:,0];vz=.22*a[:,1]
    jac=np.log((np.pi*24.)*(np.pi*.22)) +np.log1p(a*a).sum(1)
    pa=np.column_stack([np.broadcast_to(z['approx'],(n,5)),depth,vz,M])
    dy=taylor(Tt,pa)
    ref=motion(t-T[0],p,coef,co,omega,kind)
    offset=as_obs(z,dy,ref*z['approx'][4],f)
    Y=z['G']-offset@z['W'].T
    noise=ndtri(u[:,4:9])
    theta=Y@z['F'].T+noise@z['chol'].T
    state=np.column_stack([theta[:,:2]+z['sep'],theta[:,2:],depth,vz,M])
    # Optionally use an alternate extraction with the sampled nuisance trend removed.
    # T[0] remains the same phase reference for every velocity series.
    bt,obs,sig=z.get('rv_frame',(T,V,S))
    pred,lp,elements=kepler(np.r_[t,bt],state)
    good=(lp>-1.e80)&(mb>5)&(mb<90)&(f<.35)
    if not good.any():raise AssertionError('empty support')
    sel=np.flatnonzero(good)
    r=state[sel];q=pred[sel,:len(t),:2]
    curve=q-r[:,None,:2]-r[:,None,2:4]*Tt[None,:,None]
    delta=as_obs(z,curve,ref[sel]*r[:,None,4,None],f[sel])
    projected=z['G']-theta[sel]@z['J'].T-delta@z['W'].T
    chi=(projected**2).sum(1)
    lnL=z['constant']-.5*chi+.5*(noise[sel]**2).sum(1)+lp[sel]+jac[sel]
    if verify:
        i=sel[0];L=z['L'];W=np.linalg.inv(z['C'])
        val=z['y']-z['H']@theta[i]-delta[0]
        v=val-L@np.linalg.solve(L.T@W@L,L.T@W@val)
        np.testing.assert_allclose(v@W@v,chi[0],atol=1.e-6)
        whole=np.c_[L,z['H']]
        l=-.5*(np.linalg.slogdet(whole.T@W@whole)[1]+np.linalg.slogdet(z['C'])[1]+(len(v)-11)*np.log(TAU))
        np.testing.assert_allclose(z['constant'],l,atol=1.e-8)
    # Add the wide-orbit velocity trend to the resolved velocities of B, integrating
    # the unknown spectrograph zero identically with and without the trend.
    R=motion(bt-T[0],p[sel],coef[sel],co[sel],omega[sel],kind,True)
    wide=pred[sel,len(t):,2]*(1.-f[sel,None])
    w=1./(sig[None,:]**2+p[sel,4,None]**2)
    def rvchi(r):
        mu=(w*r).sum(1)/w.sum(1)
        return (w*(r-mu[:,None])**2).sum(1)
    v0=obs if obs.ndim==1 else obs[sel]
    corr=.5*(rvchi(v0-R)-rvchi(v0-R-wide))
    # Compare a second wide prior flat in eccentricity (same a, angular priors).
    h=np.sqrt(np.maximum(0.,1.-co[sel]**2));k=np.linalg.norm(coef[sel,:2],axis=1)
    size=k*p[sel,0]*86400./(TAU*AU)*np.sqrt(1.-p[sel,2]**2)/h
    frac=size/np.cbrt(np.maximum(1.e-16,(mb[sel]/MJ)*(p[sel,0]/YR)**2))
    extras=np.column_stack([r,elements[sel],mb[sel],chi,corr,co[sel],omega[sel],p[sel,:2],k,size*r[:,4],frac*mb[sel],frac])
    return lnL,corr,extras,sel
FIELDS=['east','north','ve','vn','plx','z','vz','mtot','a','ewide','mb','chi','vcorr','cosi','node','P','P2','K','alpha','ms','f']
def run(i,size=17):
    num=len(setups());rep=i//num;case=setups()[i%num];z=data(case)
    name=case[0];seed=837202+rep
    n=2**size
    if i==0:check_orbits()
    u=qmc.Sobol(11,seed=seed,scramble=True).random_base2(size)
    rows=[];mom=[];rng=np.random.default_rng(813952+i)
    base=None
    for kind in ['null','E','CC','EC']+(['C'] if name in ['both','gaia','floor1'] else []):
        with np.load(path(kind,rep)) as a:
            draws=len(a['x'])
            ix=np.tile(rng.permutation(draws),int(np.ceil(n/draws)))[:n]
            p=a['x'][ix];g=a['g'][ix]
        w=[];adj=[];b=[];ids=[]
        for lo in range(0,n,2048):
            q=slice(lo,lo+2048)
            a,c,r,ii=weights(z,u[q],(p[q],g[q]),kind,lo==0)
            w.append(a);adj.append(c);b.append(r);ids.append(ii+lo)
        lnL=np.concatenate(w);corr=np.concatenate(adj);mat=np.vstack(b);ids=np.concatenate(ids)
        C=dict(zip(FIELDS,mat.T))
        wd=lnL+corr;vlog=logsumexp(wd);ww=np.exp(wd-vlog)
        if base is None:base=vlog
        r=dict(case=name,model=kind,rep=rep,n=n,seed=seed,n_bound=len(ww),logz=vlog-np.log(n),
            astrom_only=logsumexp(lnL)-np.log(n),logz_flat_e=logsumexp(wd+np.log(.49/C['ewide']))-np.log(n),
            ess=1./(ww@ww),maxshare=ww.max(),q10=ww@(C['f']<=1./11.),mass_valid=ww@(C['f']<=.5),
            ml_gaia=ww@C['chi'],logrel=vlog-base)
        for key in FIELDS:
            a=C[key]
            if key=='cosi':a=np.rad2deg(np.arccos(abs(a)))
            v=quant(a,ww)
            entry=dict(case=name,model=kind,rep=rep,parameter=key if key!='cosi' else 'i_folded',q16=v[0],q50=v[1],q84=v[2])
            ix0=a.argsort();yy=ww[ix0]
            entry['q05'],entry['q95']=np.interp([.05,.95],np.cumsum(yy)-.5*yy,a[ix0])
            mom.append(entry)
        rows.append(r)
        print(name,kind,round(r['logz'],4),round(r['logrel'],4),'ESS',round(r['ess']),flush=True)
        if name in ('gaia','gaia_legacy','both','floor1','floor3','formal'):
            ii=rng.choice(len(ww),4096,p=ww)
            writep(F/('pred_%s_%s_%s.npz'%(name,kind,rep)),meta=mat[ii],x=p[ids[ii]],g=g[ids[ii]])
    save('cd_pair_%02d.csv'%i,rows);save('cd_pars_%02d.csv'%i,mom)
if __name__=='__main__':run(*[int(x) for x in sys.argv[1:]])

