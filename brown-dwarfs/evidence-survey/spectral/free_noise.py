"""CD−35 2722 with the scan and visit noise refitted on every orbit.

The same covariance defines the full eleven-column conditional proposal,
the marginalized sky frame and the exact sky likelihood. Independent QR
projection and dense Kepler propagation provide numerical cross-checks.
"""
from pair_fit import *
assert os.environ.get('CD_FREE')=='1' and general
dll.two_sky.argtypes=[ptr,ptr];dll.two_sky.restype=None
noise_modes=['fixed','independent','grouped','scale','strict']
def scans(keys):
    with (D/'scan_errors.csv').open() as f:table=list(csv.DictReader(f))
    if keys=='strict':table=[r for r in table if int(r['strict'])>=3]
    a=lambda k:np.array([float(r[k]) for r in table])
    errs=a('strict_err' if keys=='strict' else 'err')
    body=np.array([float(r['body']=='B') for r in table])
    assert sum(body)==(15 if keys=='strict' else 16)
    if keys!='strict':return None,errs
    angle=a('spsi');x,y=np.sin(angle),np.cos(angle)
    t=(a('sday')+2455197.5-P0)/YR
    with np.load(D/'astro'/'cd_astrometry.npz') as f:pf=f['p'][a('scan').astype(int)]
    return dict(y=a('y')+a('strict_shift'),jd=a('sjd'),day=a('sday'),body=body,p=pf,
                  H=np.c_[x,y,t*x,t*y,a('scol')]),errs
def grouping(d):
    g=d['body'].astype(int);b=np.full(len(g),-1,dtype=int)
    for m in (0,1):
        j=np.where(g==m)[0];x=j[np.argsort(d['day'][j],kind='stable')]
        b[x]=np.cumsum(np.r_[0,np.diff(d['day'][x])>1.])+max(b)+1
    assert min(b)==0 and np.array_equal(np.unique(b),np.arange(max(b)+1))
    same=abs(d['day'][:,None]-d['day'])<=1.
    check=same&(g[:,None]==g)
    assert ((b[:,None]==b)[check]).all()
    return b
extras='floorA floorB sigma1 sigma2 corrA corrB'.split()
class Noise(Both):
    def __init__(self,version,law,j,mode,step):
        visits,e=scans(mode)
        super().__init__('first_loose',j,version,law,visits=visits)
        self.avail=mode
        self.mode=opt=noise_modes.index(mode)
        if mode=='strict':self.mode=opt=2
        self.orig=self.dim
        self.dim+=0 if opt==0 else 4 if opt==1 else 6
        self.labels+=extras;self.err=e
        if step:assert self.B
        assert 0<=step<=8
        self.flag|=step<<9
        z=self.z;cluster=self.c=grouping(z['raw'])
        assert np.all(z['g']==z['raw']['body'])
        v=self.img=z['C'][-10:,-10:].copy()
        v[6:,6:]-=np.diag([9.,9.,.01,.01])
        assert min(np.linalg.eigvalsh(v))>0.
        assert not np.any(z['L'][-10:])
        A=np.ascontiguousarray(np.r_[opt,max(cluster)+1,np.c_[cluster,e*e].ravel(),
               np.c_[z['L'],z['H']].ravel(),v.ravel(),87654.],dtype=float)
        dll.two_sky(self.ptr,A.ctypes.data)
    def scale(self,u):
        if self.mode==0:return np.r_[.038811744283836054,2.5925060976461825,3.,.10,0.,0.]
        q=u[self.orig:];r=.95*q[4:] if self.mode>=2 else np.zeros(2)
        return np.r_[.002*500.**q[0],.03*400.**q[1],.03*200.**q[2:4],r]
    def noise_gls(self,u):
        z=self.z.copy()
        a=self.scale(u);m=z['g'].astype(int)
        var=np.zeros(len(m)) if self.mode in (0,3) else self.err**2
        frac=a[4+m];amp=a[m]**2
        V=np.diag(var+(1.-frac)*amp)+(self.c[:,None]==self.c)*(frac*amp)
        M=self.img.copy()
        M[6:,6:]+=np.diag(np.repeat(a[2:4]**2,2))
        z['C']=C=block_diag(V,M)
        W=solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
        L=z['L'];Z,R=np.linalg.qr(W@L,mode='complete')
        z['W']=Wp=Z[:,6:].T@W
        J=Wp@z['H']
        A,R2=np.linalg.qr(J)
        z['F']=np.linalg.solve(R2,A.T)
        T=R2*np.sign(np.diag(R2))[:,None]
        z['chol']=np.linalg.inv(T)
        z['constant']=-.5*np.linalg.slogdet(C)[1]-np.linalg.slogdet(R[:6])[1]-np.linalg.slogdet(R2)[1]-.5*(len(C)-11)*np.log(TAU)
        return z,u[:self.orig]
def verify(v):
    rows=[];rng=np.random.default_rng(217293)
    for mode in noise_modes:
        for law in ['main','broad','annual','astro']:
            for j in range(4):
                for step in [0,4,8] if j>=2 else [0]:
                    p=Noise(v,law,j,mode,step);dif=[]
                    for i in range(5000):
                        u=p.transform(rng.random(p.dim));l,Y=p.call(u)
                        if l<-1.e80:continue
                        B=dict(zip(p.labels,Y))
                        a,t=slow(p,u);a.update(dict(zip(extras,p.scale(u))))
                        err=max(abs(l-t),*(abs(B[k]-s) for k,s in a.items()))
                        assert err<3.e-5,(l,t,err,mode,law,j,step,a,B)
                        dif.append(err)
                        if len(dif)>=5:break
                    assert len(dif)==5
                    rows.append(dict(input=v,law=law,model=j,mode=mode,step=step,ng=p.z['N'],groups=max(p.c)+1,
                           tested=len(dif),max_error=max(dif)))
        print(mode,max(d['max_error'] for d in rows),flush=True)
    save('sky_validate_'+v+'.csv',rows)

def point(v,law,mode,j,i,k,live):
    tag='skyfit_%s_%s_%s_%d_%d_%d'%(v,law,mode,j,i,k)
    path=F/(tag+'.npz')
    if path.exists() and (D/(tag+'.csv')).exists():return
    p=Noise(v,law,j,mode,k)
    seed=118237+int(hashlib.sha256(tag.encode()).hexdigest()[:7],16)
    rng=np.random.default_rng(seed);alg=('rwalk','rslice')[i%2];t=time.time()
    def status(r,a,b,**kw):
        if a%2500==0:print(tag,a,b,r.logz,r.delta_logz,time.time()-t,flush=True)
    sm=dynesty.NestedSampler(p.ll,p.transform,p.dim,nlive=live+90*i,rstate=rng,sample=alg,
              walks=66,slices=7,bound='multi',bootstrap=0,enlarge=1.4)
    sm.run_nested(dlogz=.065,print_func=status)
    r=sm.results;use=r.logwt>r.logz[-1]-40.
    w=np.exp(r.logwt[use]-logsumexp(r.logwt[use]))
    x=r.samples[use]
    b=[p.call(q) for q in x];y=np.array([q[1] for q in b])
    ll=np.array([q[0] for q in b])
    np.testing.assert_allclose(ll,r.logl[use],atol=1.e-7)
    for q in x[np.argsort(-w)[:6]]:
        slowval,tst=slow(p,q)
        assert abs(tst-p.ll(q))<1.e-5
    info=dict(input=v,law=law,mode=mode,model=j,rep=i,step=k,method=alg,seed=seed,live=live+90*i,
             dim=p.dim,nscan=p.z['N'],logz=r.logz[-1],error=r.logzerr[-1],ess=1./(w@w),ncall=sum(r.ncall),
             wall=time.time()-t,focus=w@((y[:,p.labels.index('Pb')]>150.)&(y[:,p.labels.index('Pb')]<200.)),
             sig1_gt1=w@(y[:,-4]>1.),sig2_gt1=w@(y[:,-3]>1.),sig1_larger=w@(y[:,-4]>y[:,-3]))
    row=dict(info)
    for label,a in zip(p.labels,y.T):
        idx=a.argsort();mass=w[idx]
        for z,h in zip(('05','16','50','84','95'),np.interp([.05,.16,.50,.84,.95],mass.cumsum()-.5*mass,a[idx])):row[label+z]=h
    if j>=2 and not k:
        start=p.flag
        for mask,name in [(64,'off_scan'),(128,'off_image'),(192,'off_sky')]:
            p.flag=start|mask
            shift=np.array([p.ll(z) for z in x])-ll
            val=logsumexp(np.log(w)+shift)
            w1=np.exp(np.log(w)+shift-val)
            row[name]=val
            row[name+'_ess']=1./(w1@w1);row[name+'_peak']=max(w1)
        p.flag=start
    writep(path,w=w,x=x,y=y,l=ll,fields=p.labels,**info)
    save(tag+'.csv',[row]);print(info,flush=True)
def path_score(v,law,mode,j,i,step):
    from scipy.optimize import brentq
    from scipy.special import expit
    p=Noise(v,law,j,mode,0)
    start=p.flag
    def score(k,x):
        p.flag=start|(k<<9)
        return np.array([p.ll(q) for q in x])
    out=[]
    for k in range(0,9,step):
        tag='skyfit_%s_%s_%s_%d_%d_%d'%(v,law,mode,j,i,k)
        with np.load(F/(tag+'.npz')) as d:
            x=d['x'];l=d['l'];w=d['w'];z=float(d['logz'])
        if k:
            a=score(k,x0)-l0;b=l-score(k-step,x)
            def left(c):return w0*expit(a-c)
            def right(c):return w*expit(c-b)
            t=brentq(lambda g:left(g).sum()-right(g).sum(),-250.,250.)
            def ess(v):return v.sum()**2/(v@v)
            out.append(dict(input=v,law=law,mode=mode,model=j,rep=i,step=step,lo=(k-step)/8.,hi=k/8.,
                swap_cost=-t,nested=z0-z,overlap=2.*left(t).sum(),ess_left=ess(left(t)),ess_right=ess(right(t))))
        x0,l0,w0,z0=x,l,w,z
    save('skypath_%s_%s_%s_%d_%d_%d.csv'%(v,law,mode,j,i,step),out)
    print(v,law,mode,j,i,step,sum(a['swap_cost'] for a in out),min(a['overlap'] for a in out))
def run(v,law,mode,t,live,step=0):
    if step:
        i,j=divmod(t,2);j+=2
        for k in range(step,9,step):point(v,law,mode,j,i,k,live)
        path_score(v,law,mode,j,i,step)
    else:
        i,j=divmod(t,4)
        point(v,law,mode,j,i,0,live)
if __name__=='__main__':
    if sys.argv[1]=='check':verify(sys.argv[2])
    else:run(*sys.argv[1:4],*map(int,sys.argv[4:]))

