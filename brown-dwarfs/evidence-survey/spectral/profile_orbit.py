"""Fit correlated intrinsic line variability and Doppler orbital motion.

The data here are the 22 public nights only. The published-only difference
has no matched shape indicator. It is excluded. Compare models using only
one extraction, one width for the relative-profile prior and the same data.
"""
import os,sys
os.environ.update(CD_GENERAL='1',CD_SEGMENTS='1',CD_FREE='1',CD_GP='1')
from rgp import *
from pathlib import Path
from scipy.linalg import helmert
from scipy.special import logsumexp
from noise_post import quantile
import basis_gls as bg
H=D/'profiles'
STORE=D.parent/'outputs'/'cd_profiles'
# Kernel, even coefficient width, odd coefficient width. The scale is the
# change in apparent velocity per unit of profile distortion, dimensionless.
cases=dict(fixed=('d50_s075',0.,0.),joint=('d50_s075',.7,.7),
    narrow=('d35_s075',.7,.7),weak=('d50_s075',.20,.20),
    stiff=('d50_s025',.7,.7),lax=('d50_s075',1.50,1.50),
    skew=('d50_s075',0.,.70),even=('d50_s075',.70,0.),
    vel=('standard',0.,0.),scale2=('d20_s075',.7,.7))
# Conditional deletion of Doppler measurements. The saturation step
# (including every line-shape observation) is identical on both sides.
# The four extrema are identified retrospectively in Hoy et al.
hold={'s1':(0,1,2,3,4,5,6,7,8,9,10),'s2':(11,13,14,15,16,17,18,19,20),
      's3':(21,22),'four':(1,2,11,13),'p1':(1,2),'p2':(11,13)}
for fold in hold:
    for key in ('vel','joint','fixed'):cases[fold+'-'+key]=cases[key]
for label in ('plus','minus','quarter','half','off','small','fast','wild00','wild01','wild02','wild03'):
    cases['mock'+label]=('mock'+label,.7,.7)
for band in ('short','long','ordereven','orderodd'):
    cases[band+'X']=(band,.70,.70)
    cases[band+'V']=(band,0.,0.)
for s in ('ext','ext17','ext19','extDry'):
    cases[s+'X']=(s+'_wide',.70,.70)
    cases[s+'V']=(s+'_wide',0.,0.)
    cases[s+'R']=(s+'_flat',0.,0.)
for tag in ['all18','out17','out18','out19','outDry']:
    for k in ['diffbase','diffmedian','diffshared','diffindiv','tangentmedian','tangentindiv']:
        for suffix,slope in [('X',.70),('V',0.)]:
            cases[tag+k+suffix]=(tag+k,slope,slope)
for extraction in ('optA','optB','dryA','dryB','boxA','boxB'):
    for suffix,term,k in [('r','rigid',0.),('j','wide',.70),('f','wide',0.)]:
        cases[extraction+suffix]=(extraction+'_'+term,k,k)
for profile in ('nl5','nl35','nl20','nlFine','nlWide','nlCut','nlClip','nlL2','nlTight','nlWeak'):
    for suffix,a,b in [('X',.70,.70),('V',0.,0.),('O',0.,.70),('E',.70,0.)]:
        cases[profile+suffix]=(profile,a,b)
for origin in ['bt18','bt17','bt19','rot8','rot11','matched']:
    for model in ['theory','dual','plus','triple','static','btWidth','btOdd','reverse','ref','rigid']:
        key='cm'+origin+model
        for q,width in [('X',.70),('V',0.)]:cases[key+q]=(key,width,width)
cases['nl0R']=('nl0',0.,0.)
for profile in ('obsFixed','obsWater','obsDet','obsFull','obsTight','obsFree','obsRigid','obsPlacebo'):
    for suffix,e,o in [('X',.7,.7),('V',0.,0.),('O',0.,.7),('E',.7,0.)]:
        cases[profile+suffix]=(profile,e,o)
laws=['broad','red','earth','annualGP','quasi','annred','annual']
lib=ct.CDLL(str(D.parent/'lib'/'profiles.so'))
lib.profile_eval.argtypes=[ptr,ptr,ct.c_int,ptr,ct.c_int,ptr,ptr]
lib.profile_eval.restype=ct.c_double
def tables(name):
    with np.load(H/('fit_'+name+'.npz')) as h:
        y,C,v,Q,t=[h[k] for k in ('vel','C','v','Q','time')]
    m=len(y);u=m-1;assert m==22 and len(v) in (u,3*u)
    b=np.zeros((3,u));M=np.zeros((3*u,3*u))
    b.ravel()[:len(v)]=v;M[:len(v),:len(v)]=C
    return t,u,b,M,Q
def projection(b,M,Q,alpha):
    u=len(Q)
    W=np.kron([1.,-alpha[0],-alpha[1]],Q.T)
    mu=W@b.ravel()*1000.
    C=W@M@W.T*1.e6+np.ones((len(mu),len(mu)))*2500.
    return mu,(C+C.T)*.5
def poly(b,M,Q):
    # Polynomial in a,b for the response C_vv - a (C_ve + C_ev)
    # - b (C_vo + C_ov) + a^2 C_ee + a b (C_eo + C_oe) + b^2 C_oo.
    u=len(Q)
    z=lambda i,j:Q.T@M[u*i:u*(i+1),u*j:u*(j+1)]@Q*1.e6
    s=lambda i,j:z(i,j)+z(j,i)
    m=np.column_stack((b[0],-b[1],-b[2]))
    return Q.T@m*1000.,np.stack([z(0,0)+2500.,-s(0,1),-s(0,2),z(1,1),s(1,2),z(2,2)],axis=2)
class Shape(fn.Noise):
    def __init__(self,which,law,j):
        obs=bg.read(H/'night.csv');info=bg.read(D/'epochs.csv')
        indices=np.array([int(r['ix']) for r in obs if r['name']=='standard'])
        retained=~np.isin(indices,hold.get(which.split('-')[0],()))
        if retained.all():
            super().__init__('rawsegSpline','broad',j,'grouped',0)
        else:
            # Register only the selected epochs with the base solver,
            # placing the time origin at the first included B spectrum.
            # Inject the selected frame solely during object construction.
            import segment_gls as gls
            from unittest.mock import patch
            full=gls.series('rawsegSpline','broad')
            series=tuple(np.ascontiguousarray(q[retained]) for q in full)
            with patch.object(gls,'series',return_value=series):
                super().__init__('rawsegSpline','broad',j,'grouped',0)
            assert len(self.rvb[0])==np.sum(retained)
        self.retained=retained
        assert self.dim==self.orig+6
        self.opt=which;self.kind=law;name,se,so=cases[which]
        self.coef=np.array([se,so]);self.sel=self.coef>0
        self.ncoef=int(sum(self.sel));self.ngp=(2+int(law=='quasi')) if law in kinds else 0
        self.code=kinds.index(law) if self.ngp else 0
        self.dim+=self.ncoef+self.ngp
        self.labels=self.labels[:-6]+labels+self.labels[-6:]+['slopeEven','slopeOdd']
        t,u,b,m,Q=tables(name)
        t=t[retained];Q=Q[:,retained]
        self.mat=(b,m,Q)
        assert np.allclose(t,self.rvb[0],atol=1.e-6,rtol=0.)
        self.earth=np.array([float(info[i]['BERV']) for i in indices[retained]])
        self.annual=0.
        if law in ('annred','annual'):
            s=nuisance('pub23','annual',(t-2460230.,None,None,self.earth,None,None))
            self.annual=s@s.T
        a=np.ascontiguousarray(np.r_[len(t),self.code,np.zeros(len(t)**2),t,self.earth,32322.])
        dll.two_extras(self.ptr,-1,a.ctypes.data)
        y,V=poly(b,m,Q);V[:,:,0]+=self.annual
        self.packed_shape=np.ascontiguousarray(np.r_[y.ravel(),V.ravel(),62426.])
        self.norm=np.r_[self.norm,np.arange(self.dim-self.ncoef,self.dim,dtype=int)]
    def slopes(self,x):
        a=self.coef.copy()
        if self.ncoef:a[self.sel]*=x[-self.ncoef:]
        return a
    def invoke(self,x,out=None):
        assert x.flags.c_contiguous and len(x)==self.dim
        a=self.slopes(x)
        l=lib.profile_eval(self.ptr,x.ctypes.data,self.flag,None if out is None else out.ctypes.data,
                   self.ngp,a.ctypes.data,self.packed_shape.ctypes.data)
        if out is not None:out[-2:]=a
        return l
    def ll(self,x):
        y=self.invoke(x);return y if y>-1.e80 else -np.inf
    def call(self,x):
        o=np.zeros(len(self.labels));return self.invoke(x,o),o
    def pars(self,x):
        if self.ngp==0:return np.array([0.,3.*np.sqrt(365./3.),0.])
        return GP.gp(self,x[:self.orig+6+self.ngp])
    def noise_gls(self,x):
        # Independent check. Form the data directly as L C L^T and add
        # the kernels in dense covariance space, then hand the square
        # root to the stable Python reference.
        z,p=super().noise_gls(x[:self.orig+6])
        t=self.rvb[0];d,C=projection(*self.mat,self.slopes(x))
        V=C+self.annual
        if self.ngp:
            amp,w,cycle=self.pars(x)
            tt=self.earth if self.kind=='earth' else t
            b=abs(tt[:,None]-tt)/w
            if self.kind=='annualGP':b=365.25/np.pi*np.sin(b*w*np.pi/365.25)/w
            if self.kind in ('earth','annualGP'):k=np.exp(-.5*b*b)
            elif self.kind=='quasi':k=np.exp(-b/cycle)*np.cos(TAU*b)
            else:k=(1.+np.sqrt(3.)*b)*np.exp(-np.sqrt(3.)*b)
            V=V+amp**2*k
        assert np.linalg.eigvalsh(V)[0]>1.
        self.noise=np.linalg.cholesky(V-np.eye(len(V)))
        self.rvb=t,d,np.ones(len(t))
        return z,p
def validate(size,opts):
    rng=np.random.default_rng(2114596);tab=[]
    for opt in opts:
        for law in laws:
            for j in range(4):
                h=Shape(opt,law,j);err=[]
                if opt=='vel':
                    ref=GP('rawsegSpline',law,j,'grouped',0) if law in kinds else None
                for i in range(4000):
                    x=h.transform(rng.uniform(.01,.99,h.dim));f,o=h.call(x)
                    if f<-1.e80:continue
                    h.noise_gls(x)  # preload the slope-dependent data for the dense RV reference
                    a=dict(zip(h.labels,o));b,v=slow(h,x)
                    b.update(dict(zip(extras,h.scale(x[:h.orig+6]))))
                    b.update(dict(zip(labels,h.pars(x))))
                    e=max(abs(f-v),max(abs(a[t]-w) for t,w in b.items()))
                    if opt=='vel' and ref is not None:
                        f0,p=ref.call(x);e=max(e,abs(f0-f))
                    assert e<.00005,(opt,law,j,f-v,e)
                    err.append(e)
                    if len(err)==size:break
                assert len(err)==size
                tab.append(dict(case=opt,law=law,j=j,n=len(err),max_error=max(err)))
        print(opt,max(q['max_error'] for q in tab),flush=True)
    out='check_folds' if any('-' in name for name in opts) else 'check_solver'
    if opts[0].startswith('mock'):out='check_injections'
    if opts[0].startswith(('opt','dry','box')):out='check_nods'
    if opts[0].endswith(('X','V')):out='check_independent'
    if opts[0].startswith('ext'):out='check_external'
    if opts[0].startswith('nl'):out='check_nonlinear'
    if opts[0].startswith(('obs','cm')):out='check_'+opts[0]
    bg.save(H/(out+'.csv'),tab)

def trial(tag,kind,j,rep,live):
    h=Shape(tag,kind,j);tic=time.time()
    STORE.mkdir(exist_ok=True,parents=True)
    key='%s_%s_%d_%d'%(tag,kind,j,rep)
    seed=int(hashlib.sha256(('v2_'+key).encode()).hexdigest()[:7],16)+723
    options=dict(sample='rwalk',walks=75) if rep%2==0 else dict(sample='rslice',slices=7)
    def status(r,a,b,**kw):
        if a%2500==0:print(key,a,b,round(r.logz,3),round(r.delta_logz,3),time.time()-tic,flush=True)
    sm=dynesty.NestedSampler(h.ll,h.transform,h.dim,nlive=live,bound='multi',
            bootstrap=0,enlarge=1.4,rstate=np.random.default_rng(seed),**options)
    sm.run_nested(dlogz=.06,print_func=status)
    z=sm.results;mask=z.logwt>z.logz[-1]-45.
    w=np.exp(z.logwt[mask]-logsumexp(z.logwt[mask]));x=z.samples[mask]
    t=[h.call(u) for u in x]
    a=np.array([v for v,_ in t]);y=np.array([d for _,d in t])
    np.testing.assert_allclose(a,z.logl[mask],rtol=0.,atol=1.e-7)
    err=[]
    for u in x[np.argsort(-w)[:5]]:
        h.noise_gls(u)
        err.append(abs(slow(h,u)[1]-h.ll(u)))
    assert max(err)<1.e-5
    row=dict(nights=sum(h.retained),case=tag,profile=cases[tag][0],even=cases[tag][1],odd=cases[tag][2],
        law=kind,j=j,rep=rep,live=live,algorithm=options['sample'],seed=seed,
        ncall=sum(z.ncall),n=len(w),dim=h.dim,logZ=z.logz[-1],error=z.logzerr[-1],
        ess=1./(w@w),peak=max(w),check=max(err),seconds=time.time()-tic)
    for k in ['Pb','Jb','Kb','eb','ms','alphaB','slopeEven','slopeOdd','mb','Pa','ma']:
        a=y[:,h.labels.index(k)]
        for l,b in zip(['05','16','50','84','95'],quantile(a,w)):row[k+l]=b
    if j>=2:
        p=y[:,h.labels.index('Pb')]
        row.update(peak170=w@((p>150.)&(p<200.)),alias=w@((p>104.)&(p<123.)),
                   near=w@(abs(p-171.11)<5.))
    np.savez_compressed(STORE/(key+'.npz'),w=w,x=x,y=y,fields=h.labels,ll=z.logl[mask],logz=row['logZ'],seed=seed)
    bg.save(H/('orbit_'+key+'.csv'),[row])
    print(key,row['logZ'],row['slopeOdd50'],row['Pb50'],row['seconds'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':validate(int(sys.argv[2]),sys.argv[3].split(','))
    else:
        i=int(sys.argv[1]);opts=sys.argv[2].split(',');tests=sys.argv[3].split(',')
        t,k=divmod(i,len(tests));r,c=divmod(t,len(opts));r+=int(sys.argv[5])
        for j in map(int,sys.argv[6]):trial(opts[c],tests[k],j,r,int(sys.argv[4]))

