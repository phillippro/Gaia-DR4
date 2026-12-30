"""Full CD-35 2722 joint evidence, including a possible planet on star A.

An A companion imparts a direct signal in the A scans and A RVS series.
A moon perturbs the B scans and CRIRES+ velocities. They have opposite
signs in B minus A imaging. Under every hypothesis the wide orbit is
refitted and its RV term is included on BOTH sides. Test the published
period neighborhood on B. A separate search has a much wider B prior.

The new visits under 'raw' are used as replacements only. The two RVS
series have unrelated zero points. A broad log-uniform scatter on the
primary accounts for the Gaia RVS velocity dispersion. Precomputations in
projection.py and the numerical C++ likelihood are independently verified
by dense fits, including normalization and both signs of the direct signals.
"""
from restricted import *
from scipy.special import ndtri
import dynesty
import hashlib
import sys,os
general=os.environ.get('CD_GENERAL')=='1'
segments=os.environ.get('CD_SEGMENTS')=='1'
dll=ct.CDLL(str(D.parent/'lib'/('two_gp.so' if os.environ.get('CD_GP')=='1' else 'two_segments.so' if segments else 'two_noise.so' if os.environ.get('CD_FREE')=='1' else 'two_masked.so' if os.environ.get('CD_MASKS')=='1' else 'two_wide.so' if general else 'two.so')))
if general:
    import full_control as fc
    dll.two_extras.argtypes=[ptr,ct.c_int,ptr];dll.two_extras.restype=None
for name,r,args in [('two_init',ptr,[ptr]),('two_free',None,[ptr]),('two_value',ct.c_double,[ptr,ptr,ct.c_int,ptr])]:
    f=getattr(dll,name);f.argtypes=args;f.restype=r
fields='mtot mb z vz east north ve vn plx aw ew chi ast Lb corr La Ja Jb Pb eb Kb frac ms alphaB ciB nodeB g0 g1 phiB Pa ma alphaA ea ciA Ka'.split()
ccases={x[0]:x for x in setups2()}
ccases.update({c[0]:c for c in setups() if c[0] in ['shared','floor035','formal']})
def record(q):
    return float(q)
def primary():
    with (D/'gaia_rvs_A.csv').open() as f:r=list(csv.DictReader(f))
    assert len(r)==len(set(u['transit_id'] for u in r))==26
    a=np.array([[float(t['bjd_tdb']),float(t['rv_kms'])*1000.,float(t['sigma_kms'])*1000.] for t in r])
    assert (a[:,2]>0.).all();a[:,1]-=np.median(a[:,1])
    return a
def season_mask(key,t):
    """Exclusion on B only. A, the sky and the normalized orbit priors are unchanged."""
    if 'hold' not in key:return np.ones(len(t),bool)
    h=int(key.split('hold')[1])
    assert h in (1,2,3)
    keep=np.where(t<2460500.,1,np.where(t<2460900.,2,3))!=h
    assert np.any(keep) and not keep.all()
    return keep
def visit_data(key):
    key=key.split('hold')[0]
    if segments:
        assert 'seg' in key
        key='raw' if key.startswith('raw') else 'pub'
    if key=='pub':return None
    with (D/'visit_updates.csv').open() as f:g=[r for r in csv.DictReader(f) if r['version']==key]
    g.sort(key=lambda r:r['night']);assert len(g)==2
    def c(*tags):
        a=np.array([[float(r[t]) for t in tags] for r in g])
        return a if len(tags)>1 else a.ravel()
    return dict(g_jd=c('jd'),g_xy=c('east','north'),g_sig=c('eE','eN'),g_rho=c('rho'))
class Both:
    def __init__(self,name,h,cat='pub',law='main',mass_norm=None,visits=None):
        self.flag=h;self.B=bool(h&2);self.A=bool(h&1)
        self.intA=(1000.,10000.) if law=='long' else (10.,1000.)
        self.name=name;self.cat=cat;self.law=law
        self.z=z=data(ccases[name],visit_data(cat),visits)
        self.labels=fields+[tag+str(i) for i in range(len(z['t'])-z['N']) for tag in ('dx','dy')]
        a=self.a=primary() if law!='noRVS' else np.zeros((0,3))
        self.wide=(.48,37.) if z['massive'] else (.43,31.)
        self.np0=mass_norm if mass_norm is not None else prior_norm('E',z['massive'],0)
        self.rvb=frame=(T,V,S)
        self.blind=False;self.noise=np.empty((len(T),0))
        if general:
            self.flag|=fc.define(law);self.blind=bool(self.flag&16)
            if segments:
                from segment_gls import series
                from scipy.linalg import helmert
                t,b,s,self.noise=series(cat,law)
                self.rvb=frame=(t,b,s)
                W=helmert(len(t))
                cov=np.diag(s**2)+self.noise@self.noise.T
                lam,U=np.linalg.eigh(W@cov@W.T)
                extra=np.ascontiguousarray(np.r_[np.c_[lam,U.T@W].ravel(),8424.])
            else:
                self.noise=fc.columns(law)
                if 'hold' in cat:
                    keep=season_mask(cat,T)
                    self.rvb=frame=tuple(a[keep] for a in frame)
                    self.noise=np.ascontiguousarray(self.noise[keep])
            self.np0=fc.norm(law,z['massive'])
        else:assert law in ('main','long','noRVS')
        self.dim=11+7*int(self.B)+7*int(self.A)
        W=z['W']
        self.packed=np.ascontiguousarray(np.r_[
            len(z['t']),z['N'],len(z['y']),len(a),len(frame[0]),P0,frame[0][0],z['constant'],self.np0,z['sep'],
            self.intA,self.wide,z['t'],np.c_[z['g'],z['v']].ravel(),np.c_[z['y'],z['H']].ravel(),
            (W.T@W).ravel(),(z['F']@W).ravel(),z['chol'].ravel(),a.ravel(),np.column_stack(frame).ravel(),41935.],dtype=float)
        self.norm=np.array([0,1,4,5,6,7,8]+([14,15] if self.B else []),int)
        self.ptr=dll.two_init(self.packed.ctypes.data)
        if segments:dll.two_extras(self.ptr,len(frame[0])+1,extra.ctypes.data)
        elif general:dll.two_extras(self.ptr,self.noise.shape[1],self.noise.ctypes.data)
    def __del__(self):
        if getattr(self,'ptr',None):dll.two_free(self.ptr)
    def transform(self,u):
        x=u.copy();x[self.norm]=ndtri(x[self.norm]);return x
    def ll(self,x):
        z=dll.two_value(self.ptr,x.ctypes.data,self.flag,None)
        return z if z>-1.e80 else -np.inf
    def call(self,x):
        a=np.empty(len(self.labels));s=dll.two_value(self.ptr,x.ctypes.data,self.flag,a.ctypes.data)
        return s,a
def slow(p,x):
    # Independent numpy and scipy reference including stable dense GLS fits.
    T,V,S=p.rvb
    z=p.z
    if hasattr(p,'noise_gls'):
        z,x=p.noise_gls(x)
    mt=p.wide[0]+.05*x[0];mb=p.wide[1]+8*x[1]
    depth=24.*np.tan(np.pi*(x[2]-.5));vz=.22*np.tan(np.pi*(x[3]-.5));f=mb/(mt*MJ)
    jac=np.log((24.*np.pi)*(.22*np.pi))+np.log1p((depth/24.)**2)+np.log1p((vz/.22)**2)
    jb=x[9]*200.;ja=30.*(1.e4/30.)**x[10]
    b='E' if p.B else 'null'
    v=np.zeros((1,5));v[:,4]=jb;g=np.zeros((1,4))
    if p.B:
        pb,dp=fc.period(p.law,x[11]) if general else (150.*(4./3.)**x[11],0.)
        jac+=dp
        v[0,:4]=[pb,0.,.6*x[12],x[13]]
    mat=rvdesign(T-T[0],v,b)
    if general:lh,H,y=fc.reference(p,mat,x,jb)
    else:
        lh,H,y,*_=like(V,S,v[:,4],mat,True)
        np.testing.assert_allclose(lh[0],direct(V,S,jb,mat[0]),atol=2.e-8)
    ci=om=0.
    if p.B:
        g[0,:2]=250.*np.linalg.solve(H[0].T,y[0]+x[14:16])
        a=float(efrac(v,g,np.array([mb]),b)[0])
        gamma=np.sqrt(1.-(11.*a)**2)
        ci=(2.*x[16]-1.)*gamma;om=TAU*x[17];jac+=np.log(gamma/p.np0)
    rp=motion(z['t']-T[0],v,g,np.array([ci]),np.array([om]),b)[0]
    ra=np.zeros_like(rp);av=np.zeros(len(p.a))
    if p.A:
        i=x[-7:];period=p.intA[0]*(p.intA[1]/p.intA[0])**i[0];m=.03*(13./.03)**i[1]
        u=np.r_[z['t'],p.a[:,0]]-P0
        e=.8*i[2];c=2*i[3]-1.
        omega,w,l=TAU*i[4:]
        K=(m/(mt*MJ-mb))*(mt-mb/MJ)**(1./3.)*(period/YR)**(2./3.)*TAU*AU/(period*86400.)*np.sqrt((1.-c*c)/(1.-e*e))
        m1=np.array([[period,0.,e,l/TAU,0.]])
        m2=np.array([[K*np.cos(w),-K*np.sin(w),0.,0.]])
        r=motion(u,m1,m2,np.array([c]),np.array([omega]),'E')[0]
        ra=r[:len(rp)]
        if len(p.a):av=motion(u[len(rp):],m1,m2,np.array([c]),np.array([omega]),'E',True)[0]
    def direct_both(delta,pl):
        n=z['N']
        part=as_obs(z,delta[None],rp[None]*pl,np.array([f]))[0]
        if p.B and p.flag&~63:
            keep=(z['g']*0. if p.flag&64 else z['g']-(1. if p.flag&256 else (p.flag>>9)/8.))
            part[:n]+=pl*(keep-z['g'])*(z['v']*rp[:n]).sum(1)
            if p.flag&128:part[n:]-=pl*rp[n:].ravel()
        part[:n]+=pl*(1.-z['g'])*(z['v']*ra[:n]).sum(1)
        part[n:]-=pl*ra[n:].ravel()
        return part
    st=np.r_[z['approx'],depth,vz,mt]
    a=taylor(z['T'],st[None])[0]
    r=direct_both(a,st[4])
    theta=z['F']@z['W']@(z['y']-r)+z['chol']@x[4:9]
    state=np.r_[theta[:2]+z['sep'],theta[2:],depth,vz,mt]
    dates=np.r_[z['t'],T,p.a[:,0]]
    prof,log,elem=kepler(dates,state[None]);prof=prof[0]
    m=len(z['t'])
    val=prof[:m,:2]-state[:2]-state[2:4]*z['T'][:,None]
    r=direct_both(val,state[4])
    C=np.linalg.cholesky(z['C'])
    B=solve_triangular(C,z['L'],lower=True)
    e0=solve_triangular(C,z['y']-z['H']@theta-r,lower=True)
    e=e0-B@np.linalg.lstsq(B,e0,rcond=None)[0]
    chi=e@e
    lpos=jac+z['constant']-.5*chi+.5*x[4:9]@x[4:9]+log[0]
    rb=V-motion(T-T[0],v,g,np.array([ci]),np.array([om]),b,True)[0]
    zero=p.noise
    corr=0. if p.blind else (direct(rb-(1.-f)*prof[m:m+len(T),2],S,jb,zero)-direct(rb,S,jb,zero))
    la=direct(p.a[:,1]-av+f*prof[m+len(T):,2],p.a[:,2],ja,np.empty((len(p.a),0))) if len(p.a) else 0.
    if not p.A and not general:
        u=x[:9].copy()
        from scipy.special import ndtr
        u[p.norm[:7]]=ndtr(u[p.norm[:7]])
        tmp=np.r_[u,.5*(1.+ci),om/TAU]
        test,rc,*_=weights(z,tmp[None],(v,g),b,True)
        np.testing.assert_allclose(corr,rc[0],atol=1.e-7)
        np.testing.assert_allclose(lpos,test[0]+(np.log(gamma/p.np0) if p.B else 0.),atol=1.e-6)
    return dict(chi=chi,ast=lpos,Lb=lh[0],corr=corr,La=la,east=state[0],north=state[1],g0=g[0,0],g1=g[0,1],
                ciB=ci,plx=state[4]),lpos+lh[0]+corr+la


def plan(law):
    if general and law in fc.laws:return ['first_loose','both_loose','second_loose','paired','noG','both_mid','scans','grouped_loose']
    return {'main':['first_loose','paired','second_loose','both_loose','both_mid','noG','scans','only1','only2','grouped_loose','paired_heavier','formal','shared','floor035'],
        'long':['first_loose','paired','second_loose','both_loose','both_mid','noG'],
        'noRVS':['first_loose','paired','both_mid','noG']}[law]
def check(cat='pub'):
    rows=[];rng=np.random.default_rng(213447)
    for law in ('main','long','noRVS'):
        for name in (['first_loose','paired','scans','grouped_loose','paired_heavier','formal'] if law=='main' else ['paired','noG']):
            for flag in range(4):
                p=Both(name,flag,cat,law)
                errors=[];n=0;tests=0
                for i in range(1000):
                    x=p.transform(rng.random(p.dim))
                    l,q=p.call(x)
                    if l<-1.e80:continue
                    assert l==p.ll(x)
                    a=dict(zip(p.labels,q))
                    v,z=slow(p,x)
                    terms={k:abs(t-a[k]) for k,t in v.items()}
                    err=max(max(terms.values()),abs(z-l))
                    assert err<2.e-5,(name,flag,err,l,z,terms)
                    errors.append(err)
                    n+=1;tests=i+1
                    if n>=6:break
                assert n==6
                rows.append(dict(cat=cat,law=law,case=name,model=flag,trials=tests,checked=n,dim=p.dim,maxerr=max(errors)))
    save('two_checks_'+cat+'.csv',rows)
    print('checked',sum(t['checked'] for t in rows),'max error',max(t['maxerr'] for t in rows),flush=True)
def one(cat,law,i,live,step=0):
    case=plan(law)[i//8];rep=i//4%2;flag=i%4
    start=time.time();p=Both(case,flag,cat,law)
    seed=546720+int(hashlib.sha256((cat+law).encode()).hexdigest()[:6],16)+i
    if step:
        assert general and os.environ.get('CD_MASKS')=='1' and 0<step<=8 and p.B
        p.flag|=step<<9
        seed+=step*197010
    nlive=live+rep*95
    rng=np.random.default_rng(seed)
    alg=['rwalk','rslice'][rep]
    tag='two_%s_%s_%03d'%(cat,law,i)
    if step:tag='exchange%d_'%step+tag
    print(tag,case,alg,'dimension',p.dim,'seed',seed,flush=True)
    def status(res,n,c,**kw):
        if n and n%2000==0:print(n,c,round(res.logz,3),round(res.delta_logz,3),round(time.time()-start,2),flush=True)
    s=dynesty.NestedSampler(p.ll,p.transform,p.dim,nlive=nlive,rstate=rng,sample=alg,walks=58,slices=7,bound='multi',enlarge=1.35,bootstrap=0)
    s.run_nested(dlogz=.063,print_func=status)
    r=s.results
    sel=(r.logwt-r.logz[-1])>-40.
    w=np.exp(r.logwt[sel]-logsumexp(r.logwt[sel]))
    x=r.samples[sel]
    vals=[p.call(t) for t in x]
    np.testing.assert_allclose(np.array([a[0] for a in vals]),r.logl[sel],rtol=1.e-8)
    y=np.array([a[1] for a in vals])
    info=dict(input=cat,case=case,law=law,model=flag,rep=rep,method=alg,dim=p.dim,seed=seed,nlive=nlive,
              norm=p.np0,logz=r.logz[-1],error=r.logzerr[-1],maxlogl=r.logl.max(),ncall=int(r.ncall.sum()),
              ESS=1./(w@w),wall=time.time()-start,included_RVA=len(p.a))
    if step:info.update(exchange=step/8.)
    row=dict(info)
    for label,a in zip(p.labels,y.T):
        idx=a.argsort();v=w[idx]
        for key,z in zip(('05','16','50','84','95'),np.interp([.05,.16,.5,.84,.95],v.cumsum()-.5*v,a[idx])):
            row[label+key]=z
    writep(F/(tag+'.npz'),x=x,y=y,w=w,fields=p.labels,**info)
    save(tag+'.csv',[row]);print(info,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':check(*sys.argv[2:])
    else:one(*sys.argv[1:3],*map(int,sys.argv[3:]))

