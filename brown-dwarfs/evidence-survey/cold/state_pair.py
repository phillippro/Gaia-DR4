"""Short-arc orbit proposals for pairs visible in Gaia detector images.

Use all original AL windows in one local likelihood. The annual angular
state is sampled in Cartesian coordinates. Evaluate an isotropic orbit
prior in that measure, including the Delaunay Jacobian. The proposal
follows the image constraints on position and proper motion and retains
both signs of the line-of-sight velocity. Derive the remaining elements
algebraically, then check Kepler propagation and the volume factor by
independent calculations. Conditional on one local image branch.
"""
from pair_copy import *
from subpair import Blend
from scipy.special import gammaln,ndtri,gammaincinv

CONFIG={
    'j2':('w22','j2Pix','field_strip_curve'),
    'j2skew':('w22','j2Pix','field_strip_skew_curve_colorpair'),
    'j2primary':('w22','j2Pix','field_strip'),
    'j2agis':('w22','j2Pix','field_strip_agis'),
    'j2odd':('w22','j2Pix','field_strip_odd'),
    'j2even':('w22','j2Pix','field_strip_even'),
    's3':('w33','subTest','field_strip_default_arc'),
    's3jerk':('w33','subTest','field_strip_default_jerk'),
    's3cal':('w33','subFull','field_strip_cal_drift_arc'),
    's3opt':('w33','subFull','field_strip_skew_cal_drift_arc'),
    's3odd':('w33','subFull','field_strip_odd_arc'),
    's3even':('w33','subFull','field_strip_even_arc'),
    's3fov1':('w33','subFull','field_strip_fov1_arc'),
    's3fov2':('w33','subFull','field_strip_fov2_arc'),
    's3a':('a33','hostTest','field_strip_cal_bjerk_jerk')
}
# The 'v2' and 'v3' series have the origin consistency screen. Keep
# the earlier configurations available for sensitivity comparisons.
for name,(target,directory,model)in list(CONFIG.items()):
    if not name.startswith(('j2','s3'))or name=='s3a':continue
    new=('v2'if name.startswith('j2')else 'v3')+name[2:]
    CONFIG[new]=(target,('ab22'if target=='w22'else 'ab33'),model+'_origin')
def calibration(code):
    k,tag,m=CONFIG[code]
    if k=='w22':a=Pixels(k,m);stem='linear'
    else:a=Blend(k,m);stem='fit'
    with np.load(WIN/tag/f'{stem}_{k}_{m}.npz')as f:
        a.noise=f['noise'];a.weight=f['weight'];a.project()
        p=f['p'];assert list(f['tags'])==a.tags
        assert np.array_equal(f['ids'],a.q.ids)
    return a,p
def norm(x):return np.linalg.norm(x,axis=-1)
def gmass(m,plx):
    return T*T*(m/J)*plx**3
def to_kepler(X,V,mu):
    # Coordinates in mas, mas/yr. TDB-like Julian years about J2017.5.
    rad=norm(X);rv=np.sum(X*V,axis=1)
    inv=2./rad-np.sum(V*V,axis=1)/mu
    a=1./np.maximum(inv,1.e-10)
    l=np.sqrt(mu*a);n=np.sqrt(mu/a**3)
    ec=1.-rad/a;es=rv/l
    e=np.hypot(ec,es)
    E=np.arctan2(es,ec)
    P=T/n
    return P,e,(E-es)/T,E,n,l,a
def elements(X,V,mu,el):
    P,e,x,E,n,l,a=el
    f=np.cos(E);s=np.sin(E);h=np.sqrt(1.-e*e)
    # X = (cos E-e) A + h sin(E) B
    # dX/dt = n/(1-e cos E) (-sin E A + h cos E B).
    U=V*((1.-e*f)/n)[:,None]
    A=(f[:,None]*X-s[:,None]*U)/(1.-e*f)[:,None]
    B=(s[:,None]*X+(f-e)[:,None]*U)/(h*(1.-e*f))[:,None]
    return np.c_[P,e,x,A[:,:2],B[:,:2]],A,B

def validate(X,V,mu,el,orb,A,B):
    # Reconstruct position and velocity at t0 and independently solve
    # the Cartesian equations. Also finite-difference the phase volume.
    from scipy.integrate import solve_ivp
    err=max(abs(predict(orb,np.zeros(1))[:,0]-X[:,:2]).max(),
            abs(predict(orb,np.zeros(1),True)[:,0]-V[:,:2]).max())
    P,e,x,E,n,l,a=el
    err=max(err,np.max(abs(norm(A)/a-1.)),np.max(abs(norm(B)/a-1.)))
    jd=0.
    for i in range(min(len(X),5)):
        def rhs(t,y):return np.r_[y[3:],-mu[i]*y[:3]/norm(y[:3])**3]
        for t in (2.57,-2.8):
            y=solve_ivp(rhs,(0.,t),np.r_[X[i],V[i]],rtol=1.e-11,atol=1.e-12,method='DOP853')
            assert y.success
            err=max(err,max(abs(predict(orb[[i]],np.array([t]))[0,0]-y.y[:2,-1])))
        # Parameter derivatives with respect to log P, e, initial mean
        # anomaly in radians, argument, node and cos(i).
        def state(v):
            k,t,f,g,h,c=v
            z=np.exp(k)
            R=(mu[i]*(z/T)**2)**(1./3.)
            u=np.array([np.cos(h),np.sin(h),0.])
            vv=np.array([-c*np.sin(h),c*np.cos(h),np.sqrt(1.-c*c)])
            A0=R*(np.cos(g)*u+np.sin(g)*vv)
            B0=R*(-np.sin(g)*u+np.cos(g)*vv)
            from scipy.optimize import brentq
            E0=brentq(lambda z:z-t*np.sin(z)-f,-4.,4.,xtol=1.e-14)
            r=(np.cos(E0)-t)*A0+np.sqrt(1.-t*t)*np.sin(E0)*B0
            v0=(T/z)/(1.-t*np.cos(E0))*(-np.sin(E0)*A0+np.sqrt(1.-t*t)*np.cos(E0)*B0)
            return np.r_[r,v0]
        v=np.array([np.log(P[i]),e[i],T*x[i],.73,2.73,.51])
        h0=2.e-6
        M=np.stack([(state(v+h0*g)-state(v-h0*g))/(2.*h0)for g in np.eye(6)])
        jd=max(jd,abs(abs(np.linalg.det(M))/(l[i]**3*e[i]/3.)-1.))
    assert err<2.e-6 and jd<5.e-6,(err,jd)
    return err,jd

class LocalArc:
    def __init__(self,code,form='base',nj=72):
        self.k,self.path,self.model=CONFIG[code]
        self.code=code;self.form=form
        c=self.k=='w22'
        self.a,p=calibration(code);self.p=p
        prior=dict(parallax=33.063477912,error=.006)if c and 'free'not in form else 'flat'
        sigma=(1.45 if c else 1.35) if 'formal'not in form else 1.
        if 'large'in form:sigma=2.
        self.plx=33.063477912 if c else 20.715
        if self.k=='a33':self.plx=20.715
        z=Local(self.a,p,sigma,prior).curvature('curv'not in form)
        self.c=z;self.n=z.n
        self.met=Spectrum(z,form,nj)
        self.L=.0 if c else .5
        self.ref=p[6:10]if c else p[self.a.b:self.a.b+4]
        self.U=z.U;self.t=z.t
        # At the actual exposure times the linear part of B and the
        # linear trend of C-B are in the free astrometric subspace.
        q=z.q
        avg=lambda a:np.add.reduceat(a,q.first,axis=0)/np.bincount(q.i)
        self.Rlin=avg(self.a.rel@self.ref)
        self.Rcurve=z.R-self.Rlin
        self.Bcurve=avg(z.s-self.a.x@p[:6])+self.L*self.Rlin
        self.X=np.column_stack((z.U,z.U*z.t[:,None]))
        self.Q=np.vstack([-.5*self.X,self.X])
        self.err=np.max(abs(self.X@self.ref-self.Rlin))
        est=1.6 if c else 1.3
        if self.k=='a33':est=3.
        K=reduced(self.met,est)
        G=self.Q
        cov=np.linalg.inv(G.T@K@G)
        self.G=(K@G)@cov
        self.g0=z.F@(np.eye(len(K))-self.met.L@np.linalg.solve(np.eye(self.met.L.shape[1])/est**2+
                    self.met.L.T@z.H@self.met.L,self.met.L.T@z.H))@G@cov
        self.C=np.linalg.cholesky(cov)
        self.scale=1.50 if c else 1.55
        self.mlim=(40.,300.)if self.k!='a33'else (100.,1500.)
        if 'widemass'in form:self.mlim=(25.,900.)
        if 'calmass'in form:self.mlim=(60.,220.)
        self.plim=(1.5,2000.)
    def vector(self,sky,F):
        change=sky-self.Rlin
        return np.c_[-F[:,None]*change-self.Bcurve,change-self.Rcurve]
    def simulate(self,u,checks=False):
        # Prior in mass, F, log-period, eccentricity, mean anomaly,
        # cos i, node, pericentre. Work in state space. Local branch
        # fixes r_xy > .4 r_ref and r_xy dot r_ref > 0.
        n=len(u)
        a,b=self.mlim;mass=a*(b/a)**u[:,0]
        F=.15+.70*u[:,1]
        mu=gmass(mass,self.plx)
        R0=norm(self.ref[:2])
        p0,p1=self.plim
        rmax=2.*(mu*(p1/T)**2)**(1./3.)
        angle=np.arctan(rmax/R0)
        z=R0*np.tan(angle*(2.*u[:,2]-1.))
        wz=2.*angle*(R0+z*z/R0)
        vmax=np.sqrt(2.*mu/np.hypot(.4*R0,z))
        vz=vmax*(2.*u[:,3]-1.)
        # Conditional proposal based on the first derivative of
        # gravitational acceleration at a preliminary sky position.
        r2=z*z+R0**2
        cos=np.sum(self.ref[:2]*self.ref[2:])+z*vz
        coef=-mu/r2**1.5
        acc=coef[:,None]*self.ref[:2]
        jerk=coef[:,None]*(self.ref[2:]-3.*self.ref[:2]*(cos/r2)[:,None])
        delta=(acc@self.U.T)*(.5*self.t**2)+(jerk@self.U.T)*(self.t**3/6.)
        delta=np.clip(delta,-30.,30.)
        pred=self.ref-self.vector(delta+self.Rlin,F)@self.G-self.g0
        df=5.
        noise=ndtri(u[:,4:8])*np.sqrt(df/(2.*gammaincinv(df/2.,u[:,8,None])))
        scale=self.scale
        V=pred+scale*(noise@self.C.T)
        logq=gammaln((df+4.)*.5)-gammaln(df*.5)-2.*np.log(df*np.pi)-4.*np.log(scale)-np.log(np.diag(self.C)).sum()
        logq=logq-.5*(df+4.)*np.log1p(np.sum(noise**2,axis=1)/df)
        X3=np.c_[V[:,:2],z];V3=np.c_[V[:,2:],vz]
        el=to_kepler(X3,V3,mu)
        P,e,x,E,n0,l,A=el
        ok=(P>=p0)&(P<=p1)&(e<=.965)&(norm(X3[:,:2])>.4*R0)&(V[:,:2]@self.ref[:2]>0.)
        # Perturbing the opposite node maps (z,v_z) -> (-z,-v_z).
        idx=np.flatnonzero(ok)
        if not len(idx):return None
        el=tuple(v[idx]for v in el)
        q,Y1,Y2=elements(X3[idx],V3[idx],mu[idx],el)
        ve=je=0.
        if checks:ve,je=validate(X3[idx],V3[idx],mu[idx],el,q,Y1,Y2)
        xy=self.c.project(predict(q,self.t))
        xp=self.vector(xy,F[idx])
        # log of normalized physical state density divided by q(state).
        # The cut to the local branch is not renormalized. Do not use
        # the absolute integral for a global detection Bayes factor.
        prior=np.log(3./(2.*T**3*np.log(p1/p0)*.965))-3.*np.log(l)-np.log(e)
        weight=(prior+np.log(wz*2.*vmax)-logq)[idx]
        return dict(indices=idx,h=q,xyz=X3[idx],v=V3[idx],mass=mass[idx],F=F[idx],alpha=A[idx],
             weight=weight,power=xp,area=V[idx,1]*V[idx,2]-V[idx,0]*V[idx,3]),ve,je

def anchors(code):
    # Wide-star comparison only. No proper motion information from the
    # other member enters the angular state prior or likelihood.
    a=next(r for r in rd(P/'targets.csv')if r['key']=='w'+CONFIG[code][0][1:])
    d={r['source_id']:r for r in rd(P/'data/gaia.csv')}
    star=d[a['a_id']];obj=d[a['b_id']]
    def basis(v):
        l,b=np.radians([float(v['ra']),float(v['dec'])]);x,y=np.cos(l),np.sin(l);w,h=np.cos(b),np.sin(b)
        return np.array([[-y,x,0.],[-x*h,-y*h,w],[x*w,y*w,h]])
    pm=np.array([float(star[k])for k in ('pmra','pmdec')])
    v=np.r_[pm,float(star['radial_velocity']or 0.)*float(star['parallax'])/4.74047]
    pred=(basis(obj)@basis(star).T@v)[:2]
    return pred,float(a['sep']),float(a['fiducial_A_solar'])

def calibrate_posterior(arc,A,index,rng):
    z=arc.c;met=arc.met
    S=A['power'][index]
    # Sample the exact conditional dispersion and Gaussian nuisance
    # posterior under the compressed likelihood. Test direct image
    # corrections separately.
    eta=[];jitter=[]
    for i in range(0,len(index),1024):
        q=S[i:i+1024]
        l=met.terms(q);w=np.exp(l-logsumexp(l,axis=1)[:,None])
        jj=np.sum(np.cumsum(w,axis=1)<rng.random((len(q),1)),axis=1)
        v=met.j[jj]
        p=(q@met.K+met.g)@met.V
        inv=1./(1.+met.e*v[:,None]**2)
        y=-v[:,None]*p*inv+np.sqrt(inv)*rng.standard_normal(p.shape)
        eta.append((v[:,None]*y)@met.V.T)
        jitter.append(v)
    x=S+np.vstack(eta)
    b=z.mu-x@z.M.T+rng.standard_normal((len(index),z.b))@np.linalg.cholesky(z.inv).T
    a=b[:,:6]+arc.p[:6]
    a[:,:4]+=(A['F'][index,None]-arc.L)*arc.ref
    return a,np.concatenate(jitter),b,x

def state_summary(arc,v,w):
    X=v['xyz'];V=v['v'];h=v['h'];alpha=v['alpha'];p=arc.plx
    a=X[:,0];b=X[:,1]
    e=h[:,1]
    frac=v['F'];mass=v['mass']
    area=b*V[:,0]-a*V[:,1]
    rho=np.linalg.norm(X[:,:2],axis=1)
    o=norm(X)
    k=gmass(mass,p)/o**3
    labels=dict(P=h[:,0],ecc=e,alpha=alpha,au=alpha/p,peri=alpha*(1.-e)/p,frac=frac,mt=mass,m1=mass*(1.-frac),m2=mass*frac,
          sep=rho,PA=angular(X[:,:2]),E=a,N=b,pmE=V[:,0],pmN=V[:,1],accE=-k*a,accN=-k*b,area=area,
          depth=abs(X[:,2])/p,radial=abs(V[:,2])/p*4.74047,projected=rho/p,speed=norm(V[:,:2])/p*4.74047)
    q={}
    for k,x in labels.items():qstats(q,k,x,w)
    # A few boundary and prior checks.
    q['outer_tail']=w@(h[:,0]>1000.)
    q['ecc_tail']=w@(e>.9)
    q['mass_tail']=w@(mass>.9*arc.mlim[1])
    q['m1_sub']=w@(labels['m1']<80.)
    q['m2_sub']=w@(labels['m2']<80.)
    q['m2_small']=w@(labels['m2']<13.)
    return q

def compute(tag,code,form,power,rep,level,arc=None,proposal=None):
    if arc is None:arc=LocalArc(code,form,88)
    sampler=arc if proposal is None else proposal
    N=1<<power
    seed=zlib.crc32(f'orbit_{tag}_{code}_{form}_{power}_{rep}'.encode())
    u=qmc.Sobol(9 if proposal is None else 10,seed=seed).random_base2(power)
    metric=arc.met;ref=Spectrum(arc.c,form,getattr(arc,'reference_order',132))
    chunks=[];err=qa=ge=jac=0.
    for i in range(0,N,4096):
        draw=sampler.simulate(u[i:i+4096],not len(chunks))
        if draw is None:continue
        g,ve,je=draw
        ge=max(ge,ve);jac=max(jac,je)
        g['indices']+=i
        x=g['power']
        g['ln']=metric.solve(x)
        if not len(chunks):
            err=metric.test(x[:10]);qa=max(abs(g['ln'][:256]-ref.solve(x[:256])))
        chunks.append(g)
    v={k:np.concatenate([d[k]for d in chunks])for k in chunks[0]}
    del chunks
    seed2=(seed+1150)%2**32;rng=np.random.default_rng(seed2)
    L=v['ln']+v['weight']
    kv=dict(key=arc.k,tag=tag,code=code,form=form,rep=rep,seed=seed,n=N,valid=len(L),nvisit=arc.n,
            mlo=arc.mlim[0],mhi=arc.mlim[1],phi=arc.plx,noise=arc.c.sig,timing=arc.err,
            integrate=ge,jacobian=jac,verify=err,quad=qa,min_eigen=np.min(metric.e))
    folder=WIN/tag;folder.mkdir(exist_ok=True)
    suffix=f'{code}_{form}_{rep}'
    priors={'state':L,'thermal':L+np.log(2.*v['h'][:,1]/.965)}
    if arc.k in ('w22','w33'):
        # Sensitivities to a broad pair mass scale, or the elementary
        # constraint that either visible component has mass >= 30 MJ.
        priors.update(components=np.where(v['mass']*np.minimum(v['F'],1.-v['F'])>30.,L,-np.inf),
                      narrow=L+np.log(v['mass'])-.5*((v['mass']-150.)/35.)**2)
    origin,sep,ma=anchors(code)
    check=[];pred=[]
    count=12288 if level=='full'else 4096
    for lab,l in priors.items():
        norm0=logsumexp(l)
        if not np.isfinite(norm0):continue
        w=np.exp(l-norm0)
        h=v['indices']<N//2
        cut=w>1.e-14
        data={k:x[cut]for k,x in v.items()if k in ('xyz','v','h','alpha','mass','F')}
        r=dict(**kv,prior=lab,ln=norm0-np.log(N),ess=1./(w@w),peak=max(w),
            half=abs(logsumexp(l[h])-logsumexp(l[~h])),near=sum(cut),**state_summary(arc,data,w[cut]/sum(w[cut])))
        if lab=='state':
            ix=sample(w,(np.arange(count)+rng.uniform())/count)
            rng.shuffle(ix)
            a,j,b,x=calibrate_posterior(arc,v,ix,rng)
            jn=1./count+np.zeros(count)
            for z,val in [('plx',a[:,4]),('muE',a[:,2]),('muN',a[:,3]),('jitter',j),
                     ('color',a[:,5]),('maxRel',np.max(abs(v['power'][ix,arc.n:]),axis=1))]:
                qstats(r,z,val,jn)
            r['jhigh']=np.mean(j>.85*np.max(metric.j))
            if arc.k.startswith('w'):
                speed=norm(a[:,2:4]-origin)/arc.plx*4.74047
                escape=np.sqrt(2.*T*T*(ma+v['mass'][ix]/J)/(sep*1000./arc.plx))*4.74047
                qstats(r,'wide',speed,jn);qstats(r,'wideRatio',speed/escape,jn)
                r['bound_ok']=np.mean(speed<escape)
            years=[2004.,2012.,2014.75,2016.,2017.5,2019.,2020.,2024.,2026.,2027.,2028.,2030.,2032.,2035.,2040.]
            t=np.array(years)-2017.5
            pos=predict(v['h'][ix],t)
            for i,y in enumerate(years):
                s=dict(**kv,year=y)
                q=pos[:,i]
                pa=angular(q)
                center=np.rad2deg(np.angle(np.mean(np.exp(1j*np.deg2rad(pa)))))%360.
                angle=(pa-center+180.)%360.+center-180.
                for k,o in [('E',q[:,0]),('N',q[:,1]),('sep',norm(q)),('PA',angle)]:qstats(s,k,o,jn)
                for mx in (40,60,100,150,250):s['p'+str(mx)]=np.mean(norm(q)>mx)
                pred.append(s)
            if level=='full':
                path=BASE/'state';path.mkdir(parents=True,exist_ok=True)
                np.savez_compressed(path/(tag+'_'+suffix+'.npz'),h=v['h'][ix],mass=v['mass'][ix],frac=v['F'][ix],
                    orig=v['indices'][ix],ln=v['ln'][ix],cal=a,j=j,w=w[ix],
                    **({} if 'x'not in v else dict(coords=v['x'][ix])))
            print(code,form,r['ln'],r['ess'],r['peak'],r['jitter50'],r['mt50'],r['frac50'],r['P50'],r['maxRel95'],qa,flush=True)
        check.append(r)
    save(folder/('elements_'+suffix+'.csv'),check,list(dict.fromkeys(n for b in check for n in b)))
    save(folder/('projected_'+suffix+'.csv'),pred)
if __name__=='__main__':
    tag,codes,forms,power,lev=sys.argv[1:6]
    grid=list(product(codes.split(','),forms.split(',')))
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(grid))
    compute(tag,*grid[i],int(power),rep,lev)
