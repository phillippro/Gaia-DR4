"""Native joint fit of two absolute tracks, older plates and coeval light.

As throughout, the stellar and wide-companion tracks share one parallax.
Photo.L includes one photometric likelihood, which cancels in the reported
conditional model score after subtracting the light-only normalizer.
"""
from kconditional import *
import iso
from scipy.linalg import solve_triangular
from scipy.special import logsumexp
PIC=ct.CDLL(str(HERE.parent/'lib'/'photo.so'))
PIC.pc_likelihood.argtypes=[ct.c_void_p]*5+[ct.c_double,ct.c_void_p,ct.c_int,ct.c_void_p]
PIC.pc_likelihood.restype=ct.c_double
TABLE=HERE/'light';FULL=ROOT.parent/'light'
TRANS='period ecc phase rel ci node omega'.split()
def filename(k,v,r):return f'{k}_{v}_{r}'
def orient(k,v):
    tags=v.split('_')
    stem=main_names[k]
    if 'noPS'in tags:stem=k+'-fine-deltaPi'
    if 'floor'in tags:stem=stem.replace('-fine-','-')
    if 'loosePS'in tags:stem+='-loosePS'
    return stem
def channel(r,tags):
    # PS1 optical uses G as a proxy. The yred variant moves the redder
    # two filters to J. A 2MASS catalogue position averages J & Ks light
    # fractions. WISE uses W1. No second measurement is inferred.
    if 'band' in r:return 2 if 'yred'in tags and r['band']in 'zy' else 0
    if 'tab'in r:return 3
    assert 'n_used'in r
    return 4
class Photo:
    def __init__(self,k,mode):
        self.fainter=False
        self.planet_mass=0.
        self.scene=iso.Scene(k,mode)
        self.tags=self.scene.tags
        self.key=k;self.mode=mode
        self.h=h=Test(orient(k,mode),0)
        self.npar=13
        self.period=math.log(60. if 'span'in self.tags else 20.)
        self.beta=np.zeros(5);self.bp=self.beta.ctypes.data
        self.th=np.ones(7);self.tp=self.th.ctypes.data
        self.p=np.array(h.data[:,5],copy=True);self.pp=self.p.ctypes.data
        self.channel=np.zeros(h.ng,np.int32);self.cp=self.channel.ctypes.data
        if 'ps'in h.tags:
            self.channel[h.nGaia:]=np.repeat([channel(r,self.tags)for r in h.catalog],2)
        assert self.p.flags.c_contiguous
        self.grey='grey'in self.tags
        self.dark='dark'in self.tags
    def decode(self,c):
        self.r=r=self.scene.point(c[8:13])
        if r is None:return False
        self.light=self.scene.lphot(r)
        self.h.decode(c)
        self.frac=f=r[3]
        extra=self.planet_mass
        if extra:self.frac=(r[2]+(extra if self.fainter else 0.))/(r[1]+r[2]+extra)
        P=300.*math.exp(self.period*c[2])
        w=c[7]
        # Mean longitude and pericentre are uniform. Longitude instead of
        # periastron time makes the low-eccentricity region better behaved.
        self.th[:]=P,.975*c[3],(c[4]-w+.5)%1.-.5,((r[1]+r[2]+extra)/J*(P/Y)**2)**(1./3.),2.*c[5]-1.,math.pi*c[6],T*w
        if self.dark:self.beta.fill(0.)
        elif self.grey:self.beta.fill(r[11])
        else:
            self.beta[:4]=r[11:15];self.beta[4]=(r[12]+r[13])*.5
        return True
    def calc(self):
        h=self.h
        return PIC.pc_likelihood(h.ptr,self.cp,self.pp,self.tp,self.bp,self.frac,h.up,h.model+(4 if self.fainter else 0),h.op)
    def eval(self,c):
        if not self.decode(c):return -1.e99
        return self.calc()+self.light
    def inspect(self,c):
        # Direct, whitened QR from the full covariance and an independently
        # bracketed solution of Kepler's equation. Do not reuse C++ columns.
        ref=self.eval(c)
        h=self.h;b=h.o.copy()
        assert ref>-1.e90
        if 'ps'in h.tags:D,y,C=h.design(c)
        else:
            X,y,C=check.design(h,h.u)
            D=np.c_[np.vstack((h.cols,np.zeros((len(y)-len(h.cols),h.extra)))),X]
        t,ac,ns,_,_,_,_,B,fac,*_=h.data.T
        age,m1,m2,F,L,t1,t2,_,_,_,_,*_=self.r
        p,e,ph,a,g,nd,w=self.th
        if self.planet_mass:
            if self.fainter:m2+=self.planet_mass
            else:m1+=self.planet_mass
            F=m2/(m1+m2)
        assert abs(a**3*J/(p/Y)**2-m1-m2)<1.e-8
        R=check.matrix(self.th)
        P,_=check.orbit(t,p,e,ph)
        beta=self.beta[self.channel]
        sky=(P@R[:2].T)*(F-beta)[:,None]
        if h.model&2:
            u=h.u[21:28];v=check.orbit(t,*u[:3])[0]
            sky-=(1.-beta if self.fainter else beta)[:,None]*(v@check.matrix(u)[:2].T)
        D[:len(t),h.extra+6]+=B*fac*(sky[:,0]*ac+sky[:,1]*ns)
        z=solve_triangular(np.linalg.cholesky(C),np.c_[D,y],lower=True)
        E=np.zeros((h.extra,z.shape[1]));E[:,:h.extra]=np.eye(h.extra)
        z=np.vstack((z,E))
        Q,W=np.linalg.qr(z[:,:-1]);fit=solve_triangular(W,Q.T@z[:,-1])
        resid=z[:,-1]-z[:,:-1]@fit
        l=-np.log(abs(np.diag(W))).sum()-.5*(np.linalg.slogdet(C)[1]+resid@resid+(len(y)-h.K)*np.log(T))
        err=max(abs(l+self.light-ref),abs(b[0]-resid@resid),np.max(abs(b[10:10+h.K]-fit[h.extra:])))
        # Check for stale/accumulating offsets and compare a constant colour
        # ratio B-only long orbit to ps_eval without the wrapper.
        original=h.model
        h.model=0
        h.eval(c)
        z0=h.o.copy()
        z1=self.calc()
        z2=h.eval(c)
        assert max(abs(z0-h.o))<1.e-10
        if original==0:assert abs(z1+self.light-ref)<1.e-9
        prev=self.beta.copy();self.beta.fill(F)
        assert abs(self.calc()-z2)<1.e-9
        self.beta[:]=prev;h.model=original
        self.eval(c)
        assert err<2.e-5,(err,l,self.light,ref)
        return err
def validate(k,modes,out):
    rows=[]
    for v in modes:
        obj=Photo(k,v);h=obj.h
        rng=np.random.default_rng(nam('pcValidate'+k+v))
        err=[];grid=obj.scene.grid.check(rng)
        for rep in range(16):
            while True:
                c=rng.uniform(.005,.995,size=obj.npar)
                if rep%2==0:c[:2]=.13;c[3]=.999
                if obj.decode(c):break
            h.model=rep%4
            for j in range(2):h.u[14+7*j:21+7*j]=(3.1+2.3*j,.75,.31,.004,j-.5,1.3,2.1)
            h.u[30:30+h.K]=rng.normal(size=h.K);h.u[60:]=rng.normal(size=h.extra)
            err.append(obj.inspect(c))
        zz=obj.scene.integrate(12,nam(k+v+'Test'))
        row=dict(key=k,mode=v,n=h.ng,m=len(err),qr=max(err),grid=grid,lphot=zz[0],valid=zz[1])
        print(row,flush=True);rows.append(row)
    write(TABLE/f'check_{k}_{out}.csv',rows)
def posterior(obj,U,w,rng,n=12288):
    idx=rng.choice(len(U),n,p=w)
    h=obj.h
    x=np.empty((n,len(h.o)));values=np.empty((n,len(iso.PARS)))
    th=np.empty((n,7));mag=np.empty((n,5));Jit=np.empty((n,2));lk=np.empty((n,2))
    for i,j in enumerate(idx):
        h.u[30:30+h.K]=rng.normal(size=h.K);h.u[60:]=rng.normal(size=h.extra)
        assert obj.decode(U[j])
        lk[i]=obj.calc(),obj.light
        x[i]=h.o;values[i]=obj.r;mag[i]=obj.beta;th[i]=obj.th;Jit[i]=h.u[4:6]
    a=dict(zip(iso.PARS,values.T));a.update(dict(zip(TRANS,th.T)))
    a.update(pi=x[:,36],jitA=Jit[:,0],jitB=Jit[:,1],chi=x[:,0],coeff=x)
    physical(h,a)
    amp=a['F']-mag[:,0]
    a.update(M=a['m1']+a['m2'],alpha=a['pi']*a['rel']*abs(amp),f=(a['m1']+a['m2'])*abs(amp)**3,
      kappa=(a['F']-mag[:,1])/amp,peri=a['rel']*(1.-a['ecc']),Kepler=T*KV*a['rel']/a['period']*np.sqrt((1.-a['ci']**2)/(1.-a['ecc']**2)),
      outside=(a['m1']>80.).astype(float),below=(a['m2']<=13.).astype(float),pin=(a['F']<=mag[:,0]).astype(float),
      edge=(a['m1']>obj.scene.top-1.).astype(float),beyond=(a['period']>5300.).astype(float))
    a['escape2']=42.1219*np.sqrt((h.meta[2]+a['M']/J)/a['proj'])
    a['bound2']=(a['vel']<a['escape2']).astype(float)
    a['q']=a['m2']/a['m1']
    a['dG']=a['G']-obj.scene.yG;a['dK']=a['K']-obj.scene.yK
    if np.isfinite(obj.scene.yL):a['dL']=a['logL']-obj.scene.yL
    a['log_astro']=lk[:,0];a['log_light']=lk[:,1]
    assert np.max(abs(a['f']-(a['alpha']/a['pi'])**3*(Y/a['period'])**2*J))<1.e-8
    return a,idx
def run(k,v,live,r):
    start=time.time()
    F=filename(k,v,r);obj=Photo(k,v)
    seed=nam('pc0_'+F)
    x=obj.scene.integrate(17,seed+6)
    print(F,x,flush=True)
    U,w,L,summary=run_nested(obj,live,r,seed,steps=68)
    rng=np.random.default_rng(seed+1)
    err=max(obj.inspect(c)for c in U[rng.choice(len(U),8,p=w)])
    d=dict(key=k,case=obj.h.name,mode=v,rep=r,**summary,qr=err,phot=x[0],condZ=summary['logz']-x[0],
      admissible=x[1],phot80=x[2],phot13=x[3],photfaint=x[4],photgt10=x[5])
    a,idx=posterior(obj,U,w,rng)
    assert max(abs(a['log_astro']+a['log_light']-L[idx]))<1.e-6
    # The original native-prior sample is retained for conditional velocity
    # integrations, retrievals and independent replicate comparisons.
    FULL.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(FULL/(F+'.npz'),U=U,w=w,LL=L,idx=idx,logz=d['logz'],**a)
    a.pop('coeff')
    wt=np.full(len(idx),1./len(idx))
    for nm,vec in a.items():
        if nm in ('bound2','outside','below','edge','cold','pin','beyond'):d[nm]=vec.mean()
        else:qstats(d,nm,wt,vec)
    d['seconds']=time.time()-start
    print(F,d['condZ'],d['period50'],d['m150'],d['m250'],d['f50'],d['edge'],d['seconds'],flush=True)
    write(TABLE/f'co_{F}.csv',[d])
def main():
    TABLE.mkdir(exist_ok=True)
    task,k,modes=sys.argv[1:4];keys=k.split(',');modes=modes.split(',')
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    j,l=divmod(i,len(keys));k=keys[l]
    if task=='check':return validate(k,modes,sys.argv[4])
    r,a=divmod(j,len(modes))
    return run(k,modes[a],int(sys.argv[4]),int(sys.argv[5])+r)
if __name__=='__main__':main()
