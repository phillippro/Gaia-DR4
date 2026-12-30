"""Blind long-period assignment on the two Gaia tracks. No NSS orbit is
subtracted or used for inference. A separate check can project out the
HIP 66074 stellar clock known from the ground velocities.
"""
from orbit import *
from scipy.special import logsumexp
from scipy.optimize import brentq
import time,zlib
from itertools import product
S=HERE/'longs';ROOT=HERE.parent/'outputs'/'cold_long'
engine=an.fn('wide.so')
engine.wd_sky.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p]
engine.wd_sky.restype=ct.c_double
engine.wd_velocity.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
engine.wd_velocity.restype=ct.c_double
ll.lib=lambda:engine
def nam(s):
    return zlib.crc32(s.encode('ascii'))
def qstats(d,q,w,z,levels=(.05,.16,.50,.84,.95)):
    i=z.argsort()
    vals=np.interp(levels,w[i].cumsum()-w[i]*.5,z[i])
    d.update({q+('%02d'%round(t*100.)):v for t,v in zip(levels,vals)})
def minimum(M,alpha,pi,period):
    # m / (M + m)^(2/3) = alpha / pi / P^(2/3).
    # Here M excludes m. A dark secondary gives the minimum on the
    # f_light <= f_mass branch. A luminous companion needs its own
    # flux measurement to convert a photocentre to a true mass.
    r=(alpha/pi)**3*(Y/period)**2
    m=np.cbrt(r*M*M)+r
    for _ in range(16):
        dm=(m-r*(1.+M/m)**2)/(1.+2.*r*M/(m*m)*(1+M/m));m-=dm
    assert np.allclose(m**3/(M+m)**2,r,rtol=2.e-9,atol=2.e-13)
    return m*J
def new_floor(h,sig):
    for j,r in enumerate(h.attrs):
        sf=float(r['formal' if 'pure' in h.tags else 'scaled'])
        h.data[j,4]=np.sqrt(sf*sf+sig*sig+(4. if (int(r['multi']) or int(r['blended'])) else 0.))
    h.meta[4]=min(sig,.2)**2 if 'ind' not in h.tags else 0.
class Basis(Fit):
    def __init__(self,case,mask,extra=0):
        # The dynamical and additional short-period motions are additive.
        # model = extra is reserved for the non-linear physical signals.
        h,tags=parse(case)
        assert 'nss' not in tags
        super().__init__(case+'-noRV',extra)
        self.mask=mask;self.extra_mask=extra
        self.name=case
        self.members=[i for i in (0,1) if mask & (1<<i)]
        if 'fine'in tags:new_floor(self,.025)
        if 'tiny'in tags:new_floor(self,.005)
        if 'pure'in tags:new_floor(self,.025)
        self.period0=(300.,6000.)
        if 'allP' in tags:self.period0=(20.,6000.)
        if 'span' in tags:self.period0=(300.,18000.)
        if 'very' in tags:self.period0=(40.,18000.)
        self.shape=(.03,30.)
        if 'diffuse' in tags:self.shape=(.003,100.)
        if 'clock' in tags:
            assert h=='w21'
            t,u,v,y,s,pf,c,b,d,l,_=self.data.T
            X=kepler(t,331.526,.9462,2459962.586-ll.JD)
            self.xy.append(('A331',.35*np.c_[u*X[:,0],u*X[:,1],v*X[:,0],v*X[:,1]]*((1.-b)*d)[:,None]))
        self.start=4*len(self.xy)
        for j in self.members:self.xy.append(('free'+'AB'[j],np.zeros((self.ng,4))))
        self.rebuild()
        self.Z=np.zeros(8);self.zp=self.Z.ctypes.data
        self.npar=2+4*len(self.members)
        self.step=math.log(self.period0[1]/self.period0[0])
        self.wid=math.log(self.shape[1]/self.shape[0])
    def decode(self,c):
        self.u[4]=.006*math.exp(9.*c[0]);self.u[5]=.006*math.exp(9.*c[1])
        for k,j in enumerate(self.members):
            i=2+4*k;q=4*j
            self.Z[q]=self.period0[0]*math.exp(self.step*c[i])
            self.Z[q+1]=.975*c[i+1]
            self.Z[q+2]=c[i+2]-.5
            self.Z[q+3]=self.shape[0]*math.exp(self.wid*c[i+3])
    def eval(self,c):
        self.decode(c)
        return self.engine.wd_sky(self.ptr,self.zp,self.mask,self.up,self.model,self.op)
    def dense(self,c):
        self.decode(c)
        f=self.start
        t,u,v,_,_,_,_,b,d,_,_=self.data.T
        for j in self.members:
            p,e,m,s=self.Z[4*j:4*j+4]
            X=kepler(t,p,e,-p*m)
            self.cols[:,f:f+4]=s*np.c_[u*X[:,0],u*X[:,1],v*X[:,0],v*X[:,1]]*((b==j)*d)[:,None]
            f+=4
        return ce.reference(self,self.u)
    def inspect(self,c):
        a=self.eval(c);z=self.dense(c)
        delta=np.max(abs(np.array([a-z[-1],self.o[0]-z[0],np.max(abs(self.o[10:10+self.K]-z[2])),np.max(abs(self.o[62:]-z[4]),initial=0.)])))
        assert delta<2.e-5,(self.name,self.mask,delta,a,z[-1])
        return delta
    def samples(self,U,w,rng,count,extra=None):
        idx=rng.choice(len(U),count,p=w)
        xs=[];Z=[];pars=[]
        for i in idx:
            if extra is not None:extra(int(i))
            self.u[30:30+self.K]=rng.normal(size=self.K)
            self.u[60:]=rng.normal(size=self.extra)
            self.eval(U[i]);xs.append(self.o.copy());Z.append(self.Z.copy());pars.append(self.u[:30].copy())
        X=np.asarray(xs);p,q=np.array(pars),np.array(Z)
        out=dict(pi=X[:,36],jitA=p[:,4],jitB=p[:,5],chi=X[:,0])
        if 'clock' in self.tags:
            off=62+self.start-4
            out['alpha331']=np.linalg.svd(.35*X[:,off:off+4].reshape(-1,2,2),compute_uv=False)[:,0]
        for k,j in enumerate(self.members):
            nm='AB'[j];start=62+self.start+4*k
            A=X[:,start:start+4].reshape(-1,2,2)*q[:,4*j+3,None,None]
            alpha=np.linalg.svd(A,compute_uv=False)[:,0]
            inc=np.arccos(np.clip(np.linalg.det(A)/alpha**2,-1.,1.))*180./np.pi
            P=q[:,4*j];e=q[:,4*j+1];T0=-q[:,4*j+2]*P
            v=dict(P=P,e=e,epoch=T0,alpha=alpha,i=inc,mass=minimum(self.meta[2+j],alpha,out['pi'],P))
            v['f']=alpha/out['pi']/((P/Y)**2*self.meta[2+j])**(1./3.)
            v['au']=alpha/out['pi']
            v['K']=T*KV*v['au']/P*np.sin(np.deg2rad(inc))/np.sqrt(1.-e**2)
            if j==1:
                for mass in (13,30,50,80):
                    v['m'+str(mass)]=minimum(mass/J,alpha,out['pi'],P)
            for col,val in v.items():out[nm+col]=val
        return out,idx,X,p,q
def check(cases,output):
    rows=[];rng=np.random.default_rng(4125)
    for c in cases:
        for mask in (0,1,2,3):
            m=Basis(c,mask)
            errors=[]
            for n,u in enumerate(rng.uniform(.02,.96,size=(8,m.npar))):
                m.u[30:30+m.K]=rng.normal(size=m.K);m.u[60:]=rng.normal(size=m.extra)
                if n==0:
                    u[:2]=.15;u[3::4]=.999;u[5::4]=.92
                errors.append(m.inspect(u))
            print(c,mask,max(errors),flush=True)
            rows.append(dict(case=c,m=mask,n=len(errors),difference=max(errors)))
    write(HERE/output,rows)
def run_nested(h,live,rep,seed,steps=58):
    import dynesty
    alg={'sample':'rwalk','walks':steps} if rep%2==0 else {'sample':'rslice','slices':6}
    def status(w,n,num,**kw):
        if n%2000==0:print(n,num,w.loglstar,w.logz,w.delta_logz,flush=True)
    ns=dynesty.NestedSampler(h.eval,sr.identity,h.npar,nlive=live,bound='multi',rstate=np.random.default_rng(seed),**alg)
    ns.run_nested(dlogz=.05,print_func=status,print_progress=True)
    x=ns.results
    w=np.exp(x.logwt-logsumexp(x.logwt));w/=w.sum()
    sm=dict(n=live,method=alg['sample'],it=len(w),calls=sum(x.ncall),seed=seed,
           logz=x.logz[-1],err=x.logzerr[-1],ess=1./(w@w),peak=x.logl.max())
    return x.samples,w,x.logl,sm
def save_summary(d,out):
    for col,v in out.items():qstats(d,col,np.ones(len(v))/len(v),v)
    for j in 'AB':
        if j+'P' not in out:continue
        P=out[j+'P']
        d[j+'Pover5000']=np.mean(P>5000)
        d[j+'P1200to2100']=np.mean((P>1200)&(P<2100))
        d[j+'fbelow10']=np.mean(out[j+'f']<.1)
        for u in ('','13','30','50','80'):
            k=j+('m'+u if u else 'mass')
            if k in out:d[k+'below13']=np.mean(out[k]<13.)
def base(c,m,r,folder=ROOT):
    return folder/f'{c}_{m}_{r}.npz'
def one(c,m,r,live):
    start=time.time()
    h=Basis(c,m);seed=nam(f'{c}_{m}_long_{r}')
    U,w,L,z=run_nested(h,live,r,seed)
    d=dict(case=c,m=m,rep=r,nA=int((h.data[:,7]<.5).sum()),nB=int((h.data[:,7]>.5).sum()),**z)
    rng=np.random.default_rng(seed+1)
    # Independent likelihood audit on high weight draws, not just prior points.
    d['check']=max(h.inspect(q) for q in U[rng.choice(len(U),6,p=w)])
    d['edge']=sum(w[(U[:,j]>.99)|(U[:,j]<.01)].sum() for j in range(h.npar))
    out,idx,X,p,Z=h.samples(U,w,rng,16384)
    save_summary(d,out)
    assert max(abs(h.eval(U[j])-L[j])for j in idx[:8])<1.e-7
    ROOT.mkdir(exist_ok=True,parents=True);S.mkdir(exist_ok=True)
    np.savez_compressed(base(c,m,r),U=U,w=w,ll=L,logz=z['logz'],idx=idx,coeff=X,p=p,Z=Z,**out)
    d['seconds']=time.time()-start;print(c,m,r,d['logz'],d['seconds'],flush=True)
    write(S/f'long_{c}_{m}_{r}.csv',[d])
def main():
    action,q=sys.argv[1:3];cases=q.split(',');idx=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    if action=='check':return check(cases,sys.argv[3])
    if action!='fit':raise ValueError(action)
    masks=[int(i) for i in sys.argv[3]];n=int(sys.argv[4]);start=int(sys.argv[5])
    j,m=divmod(idx,len(masks))
    one(cases[j%len(cases)],masks[m],start+j//len(cases),n)
if __name__=='__main__':main()
