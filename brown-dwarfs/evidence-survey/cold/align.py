"""Simultaneous stellar velocities, absolute astrometry of A and B,
and optional short motion on either component. Independent orbital
importance proposals and calibration checks against direct QR.
"""
import rvlong as rl
import rvtransit as rt
from skyfield import *
from scipy.optimize import minimize
from scipy.special import gammaln,gammaincinv
from scipy.linalg import block_diag
def qdraw(u,df):
    return ndtri(u[:,:-1])*np.sqrt(.5*df/gammaincinv(.5*df,u[:,-1:]))
def qlog(x,L,df):
    v=solve_triangular(L,x.T,lower=True,check_finite=False)
    n=len(L)
    return (gammaln((df+n)*.5)-gammaln(df*.5)-n*.5*np.log(df*np.pi)-np.log(L.diagonal()).sum()
         -.5*(df+n)*np.log1p(np.sum(v*v,axis=0)/df))
def columns(size,A,jit):
    Z=np.zeros((size,23));Z[:,:2]=jit;Z[:,2:9]=A
    return Z
def sky(h,x,ci,node,jit):
    A=stellar(x,ci,node);A[:,3]*=getattr(h,'scale_A',1.)
    return solve(h,columns(len(x),A,jit),1)
def grid_noise(h,signal=None,n=64):
    nodes,logw=vf.nodes(n)
    u=np.stack(np.meshgrid(nodes,nodes,indexing='ij'),axis=-1).reshape(-1,2)
    z=np.zeros((len(u),23));z[:,:2]=.006*np.exp(u*9.)
    if signal is not None:z[:,2:9]=signal
    L=solve(h,z,int(signal is not None))[:,0].reshape(n,n)
    norm=L+logw[:,None]+logw[None,:]
    weights=np.exp(norm-logsumexp(norm))
    return logsumexp(norm),nodes,weights
def pilotgrid(h,A,j0,steps=88):
    # Factorized piecewise constant proposal on both jitter variables.
    # At least 12% of each density is distributed over the entire support.
    grid=(np.arange(steps)+.5)/steps
    z=np.zeros((2*steps,23))
    z[:,:2]=j0
    z[:steps,0]=z[steps:,1]=.006*np.exp(9.*grid)
    if A is not None:z[:,2:9]=A
    L=solve(h,z,1 if A is not None else 0)[:,0].reshape(2,-1)
    return np.stack([.12/steps+.88*vf.norm(q)for q in L])
class Align:
    def __init__(self,key,case,rep,h):
        self.h=h
        self.d=d=vf.dataset(key,case)
        self.g=rl.Orb(d)
        # The velocity-only mode transforms orbital variables. It does
        # not enter as a Gaussian likelihood or fixed orbit.
        self.key=key
        self.folder='orbit'
        self.rep=rep
        self.case=case
        with np.load(vf.STORE/self.folder/f'{key}_{case}_{rep}.npz')as f:
            self.z0=f['z0'];self.L=f['Q']
        self.Zrv=float(vf.rd(vf.OUT/self.folder/f'{key}_{case}_{rep}.csv')[0]['logZ'])
        self.ld=np.log(np.diag(self.L)).sum()
        self.best=self.g.decode(self.z0[None,:])[0]
        self.factor=getattr(h,'scale_A',1.)
        self.fixed=np.array([.012,.07])
        self.ref=0.
    def prior(self,p):
        z=self.z0+p[:,:5]@self.L.T
        return self.g.logp(z)+self.ld-np.log(2.*T)
    def unpack(self,p):
        return self.g.decode(self.z0+p[:,:5]@self.L.T)
    def evaluate(self,p):
        # Only used to center proposals. Angular periodicity is allowed
        # in this optimization and handled separately in integration.
        z=self.z0+p[:,:5]@self.L.T
        ok=np.isfinite(self.g.logp(z))&(abs(p[:,5])<1.)
        y=np.full(len(p),-1.e20)
        if np.any(ok):
            x=self.g.decode(z[ok]);ix=p[ok]
            y[ok]=self.g.batch(z[ok])+self.ld-np.log(2.*T)+sky(self.h,x,ix[:,5],ix[:,6],self.fixed)[:,0]
        return y
    def modes(self):
        a=np.array(np.meshgrid(np.linspace(-.965,.965,27),T*np.arange(48)/48.)).reshape(2,-1).T
        P=np.zeros((len(a),7));P[:,5:]=a
        vals=self.evaluate(P)
        q=vals.argmax()
        z=P[q]
        self.ref=z[6]
        top=[]
        for j in np.argsort(-vals):
            if not top or all(np.hypot(rl.wrap(P[j,6]-p[6]),P[j,5]-p[5])>.70 for p in top):
                if len(top)>=2 and vals[j]<vals[q]-12.:break
                top.append(P[j])
            if len(top)>=4:break
        out=[]
        for z in top:
            x=self.fit(z)
            x[-1]=self.ref+rl.wrap(x[-1]-self.ref)
            if any(np.linalg.norm(y-x)<.01 for y in out):continue
            out.append(x)
        a=np.asarray(out);l=self.evaluate(a)
        j=np.argsort(-l);a=a[j];l=l[j]
        return a[l>l[0]-11.],l[l>l[0]-11.]
    def fit(self,x):
        u=np.r_[np.ones(5),.2,.2]
        def fun(v):
            step=2.e-5
            pts=np.vstack([v,v+step*np.eye(7),v-step*np.eye(7)])
            f=-self.evaluate(pts*u)
            return f[0],(f[1:8]-f[8:])/(2.*step)
        opt=minimize(fun,x/u,method='L-BFGS-B',jac=True,bounds=[(-20.,20.)]*5+[(-4.999,4.999),(-110.,110.)],
              options=dict(maxiter=180,ftol=2.e-12,gtol=2.e-5,maxcor=30,maxls=35))
        return opt.x*u
    def hessian(self,z):
        P=[];u=np.r_[np.ones(5),.2,.2]
        R=np.diag(u)*.001
        for i in range(7):
            for j in range(i+1):
                v,w=R[i],R[j]
                P.extend([z+v+w,z-v-w,z-v+w,z+v-w])
        v=-self.evaluate(np.array(P)).reshape(-1,4)
        a=(v[:,0]+v[:,1]-v[:,2]-v[:,3])/4.e-6
        H=np.empty((7,7));H[np.tril_indices(7)]=a
        H=np.tril(H)+np.tril(H,-1).T
        # Curvature controls importance proposals only.
        val,E=np.linalg.eigh(H)
        clamp=np.clip(val,.04,2.e7)
        C=(E/clamp)@E.T*u[None,:]*u[:,None]
        return np.linalg.cholesky(C),min(val)
    def proposal(self,u):
        modes,L=self.modes()
        hesses=[self.hessian(m)for m in modes]
        self.xc=modes[0].copy();self.ref=modes[0][6]
        if self.key=='w03':
            # The sky is invariant under a simultaneous pi shift of the
            # node and omega. Keep both peaks away from the angular cut.
            self.ref+=.25*T
        modes[:,6]=self.ref+rl.wrap(modes[:,6]-self.ref)
        self.peaks=L
        self.hmin=min(t[1]for t in hesses)
        self.hq=hesses[0][0]
        parts=[]
        # Uniform orientation component, including the poles and every
        # node, protects importance sampling against missed directions.
        parts.append((None,1.10*np.eye(5),.11,8.))
        for m,(h,_),w in zip(modes,hesses,vf.norm(.75*L)):
            parts.extend([(m,h*.99,.6*w,11.),(m,h*1.75,.25*w,9.),(m,h*3.5,.04*w,5.)])
        choices=np.cumsum([a[2]for a in parts]);choices[-1]=1.
        ij=np.searchsorted(choices,u[:,0])
        a=np.zeros((len(u),7))
        for j,(m,h,w,df)in enumerate(parts):
            use=ij==j
            if m is None:
                a[use,:5]=qdraw(u[use,1:7],df)@h.T
                a[use,5]=2.*u[use,7]-1.
                a[use,6]=self.ref+T*(u[use,8]-.5)
            else:a[use]=m+qdraw(u[use,1:9],df)@h.T
        ok=(abs(a[:,5])<1.)&(abs(a[:,6]-self.ref)<np.pi)&np.isfinite(self.prior(a))
        a=a[ok];vals=[]
        for m,h,w,df in parts:
            if m is None:l=qlog(a[:,:5],h,df)-np.log(2.*T)
            else:l=qlog(a-m,h,df)
            vals.append(l+np.log(w))
        return a,logsumexp(vals,axis=0),ok
    def run(self,u):
        a,lp,ok=self.proposal(u)
        med=self.unpack(self.xc[None,:])
        self.nom=stellar(med,*self.xc[None,5:].T)[0]
        self.nom[3]*=self.factor
        marg=pilotgrid(self.h,self.nom,self.fixed)
        jitter,proposal_j=draw(marg,u[ok,9:11])
        # Exactly evaluate both velocity and sky likelihoods at
        # independent shared elements, including the jitter parameters.
        Z=self.z0+a[:,:5]@self.L.T
        P,L,jit=self.g.batch(Z,u[ok,11:11+self.d.nj])
        x=self.g.decode(Z)
        A=stellar(x,a[:,5],a[:,6]);A[:,3]*=self.factor
        z=columns(len(a),A,jitter)
        val=solve(self.h,z,1)
        v=P+self.ld-np.log(2.*T)+L-self.Zrv-lp-proposal_j
        return dict(x=x,z=z,base=v,jit=jit,ok=ok,rv=L,keep=val)
def checks(h,z,v,m):
    return max(np.max(abs(independent(h,z[j],m)-v[j]))for j in [0,len(z)//3])
def calc(key,setup,case,power,rep,tag,extra=False):
    start=monotonic();h=build(key,setup)
    if extra:
        from bright import Bright,axis_factor,swapped
        h.scale_A=axis_factor(setup)
        d=Bright(key,case,rep,h)
    else:d=Align(key,case,rep,h)
    seed=vf.nums(f'joint_v2_{key}_{case}_{setup}_{rep}')
    u=qmc.Sobol(22,seed=seed).random_base2(power)
    v=d.run(u);raw=v['keep'];x=v['x'];z=v['z'];ok=v['ok'];n=len(x)
    normalized=z[:10,2:9].copy();normalized[:,3]/=d.factor
    qp=checks(h,z,raw,1);vel=checkrv(x[:10],normalized)
    assert qp<2.e-5 and vel<1.e-5,(qp,vel)
    t0=monotonic()
    # Independent normalization of the sky-only zero-motion and
    # B-mirror hypotheses. Reuse RV-only draws, never the sky posterior.
    null,nodes,jw=grid_noise(h,n=178 if extra else 92)
    test,_,_=grid_noise(h,n=148 if extra else 68)if rep==0 else (null,None,None)
    B=d.fixed
    m0=pilotgrid(h,None,B)
    y,jp=draw(m0,u[:,19:21])
    with np.load(vf.STORE/d.folder/f'{key}_{case}_{rep}.npz')as f:
        R=f['x'];r=R[(u[:,16]*len(R)).astype(int)]
    A=stellar(r,u[:,17]*2.-1.,T*u[:,18]);A[:,5]+=np.pi
    A[:,3]*=d.factor
    solo='solo'in setup.split('_')
    if solo:
        from bright import star_only
        e0=star_only(h,z[0]);e1=star_only(h,z[1])
        assert max(e0,e1)<2.e-5,(e0,e1)
    if extra and not solo:
        prop=swapped(h,A[:10],B,m0,nodes,jw)
        y,jp=draw(prop,u[:,19:21])
    w=np.zeros((len(u),23));w[:,:2]=y;w[:,9:16]=A
    swap=solve(h,w,0 if solo else 2)
    swaperr=checks(h,w,swap,0 if solo else 2)
    assert swaperr<2.e-5
    l=swap[:,0]-jp;swapZ=vf.logmean(l);swapP=vf.norm(l)
    w[:,9:16]=0.
    priorq=solve(h,w,0)[:,0]-jp
    referr=vf.logmean(priorq)-null
    tall=monotonic()
    R=np.flatnonzero(ok)
    ratio=np.log(n/len(u))
    params=dict(key=key,frame=setup,rv=case,rep=rep,N=len(u),seed=seed,accepted=n,nA=sum(h.data[:h.nGaia,7]==0),nB=sum(h.data[:h.nGaia,7]==1),nH=h.ng-h.nGaia,
        qr=max(qp,swaperr),vel=vel,anchor=d.peaks[0],nmodes=len(d.peaks),mincurv=d.hmin,ca=d.xc[5],oa=d.xc[6],logRV=d.Zrv,logzero=null,
        low_grid=test-null,null_test=referr,logswap=swapZ,ess_swap=1./(swapP@swapP),peak_swap=swapP.max(),acc=h.meta[5],sec_R=t0-start,sec_alt=tall-t0)
    if extra:params.update(factor=d.factor,isolated=int(solo),qr_solo=max(e0,e1)if solo else 0.)
    var=v['base']+ratio
    cos=z[:,6];sini=np.sqrt(1.-cos*cos)
    star=np.clip(.75+.06*ndtri(u[ok,21]),.5,1.)
    if key!='w14':
        from rvhosts import starmass
        star=starmass(key,u[ok,21])
    mass,axis=vf.mphys(x[:,0],x[:,1],x[:,4],star,sini)
    assert np.allclose(d.factor*axis,z[:,5])
    j=raw[:,1]
    stats=dict(star=star,period=x[:,0],K=x[:,4],e=x[:,1],mass=mass,cos=cos,i_north=np.degrees(np.arccos(-cos)),
        node_east=np.degrees((z[:,7]+np.pi)%T-np.pi),alpha=j*axis*d.factor,ja=z[:,0],jb=z[:,1])
    out=[]
    for term,off in [('primary',np.zeros(n)),('uniform_i',np.log(2./np.pi)-np.log(sini))]:
        a=summary(params,term,var+off,raw,j,stats)
        a['over_zero']=a['logz']-null;a['over_swap']=a['logz']-swapZ
        out.append(a)
    if key=='w14':
        for name,center,sd in [('lower',.69,.02),('upper',.80,.04)]:
            sm=center+sd*ndtri(u[ok,21]);ma=vf.mphys(x[:,0],x[:,1],x[:,4],sm,sini)[0]
            new=dict(stats);new.update(star=sm,mass=ma)
            a=summary(params,name,var,raw,j,new)
            a.update(over_zero=a['logz']-null,over_swap=a['logz']-swapZ)
            out.append(a)
    fp=f'{key}_{setup}_{case}_{rep}'
    F=vf.STORE/tag;F.mkdir(exist_ok=True,parents=True)
    # Store exact joint weighted samples for further posterior predictive
    # checks. These include full RV elements and orbital noise scales.
    if tag not in ('probe','brightPilot','brightPilot2'):
        np.savez_compressed(F/(fp+'.npz'),x=x,jit=v['jit'],z=z,base=var,keep=raw,star=star,mass=mass)
    G=vf.OUT/tag;G.mkdir(exist_ok=True,parents=True);vf.save(G/(fp+'.csv'),out)
    a=out[0];print(fp,'modes',d.peaks,d.xc,'scale',np.sqrt(np.sum(d.hq**2,axis=1)))
    print('RESULT',key,case,setup,*[round(a[k],6) for k in ('over_zero','over_swap','null_test','low_grid','ess','peak','halves','mass50','i_north50','ja50','jb50','qr','sec_R','sec_alt')],flush=True)
if __name__=='__main__':
    key,tag,configs,power=sys.argv[1:5];conf=configs.split(',')
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    rep,j=divmod(i,len(conf))
    if len(sys.argv)>5:rep+=int(sys.argv[5])
    calc(key,*conf[j].split('/'),int(power),rep,tag,tag.startswith('bright'))

