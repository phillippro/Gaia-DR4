"""Independent HIP 66074 velocity posterior. No catalog orbit in the likelihood.
The short-window runs condition on a periastron season identified by the
measurements. Full-band and phase tests are retained as independent checks.
"""
from long_search import *
V0=2459962.5
L0=(ll.JD-2451545.)*1.550519768e-8
ROOTV=HERE.parent/'outputs'/'vel21'
SV=HERE/'vel21'
def source(tag,r):
    s=r['inst']
    if 'hnonly' in tag:return s=='HN'
    if 'early' in tag and s.startswith('NEID'):return False
    if 'noneid3'in tag and s=='NEID3':return False
    if 'noperi'in tag and 2460624<float(r['jd'])<2460627:return False
    if 'nokeck' in tag and s=='HIRES':return False
    if 'nohn' in tag and s=='HN':return False
    if 'nohi' in tag and s=='HIRES':return False
    return 'allrv' in tag or (('last'in tag and s=='HIRES' and float(r['jd'])>2457000.) or r['main']=='1')
class RV:
    def __init__(self,case):
        self.case=case;tags=set(case.split('-'))
        self.tags=tags;self.engine=engine
        q=ll.GA[systems['w21']['a_id']]
        a,v,s=ll.qrow(q,'pmra','pmdec','parallax')
        accel=2.298e-5*(a*a+v*v)/s
        self.acc=0. if 'nosec' in tags else accel
        self.names=[];x=[];act=[];self.indices=[]
        for j,r in enumerate(read(I/'rv21.csv')):
            if not source(tags,r):continue
            name=r['inst']
            if name not in self.names:self.names.append(name)
            key='raw' if 'raw' in tags else 'rv'
            ek='raw_err' if 'raw'in tags else 'err'
            jd=float(r['jd' if 'asjd'in tags else 'bjd_tdb'])
            t=jd-V0
            x.append([t,float(r[key])-self.acc*t/Y,float(r[ek]),self.names.index(name)])
            act.append(float(r['index']) if name=='HN' else 0.)
            self.indices.append(j)
        self.x=np.ascontiguousarray(x,float)
        self.ng=len(self.names)
        self.npar=self.ng+5
        self.activity='act' in tags
        self.hn=np.array(act)>0.
        self.a=np.array(act)
        if self.activity:
            self.a[self.hn]=(self.a[self.hn]-self.a[self.hn].mean())/self.a[self.hn].std()
        self.p=np.zeros(self.npar)
        self.r=np.zeros(24)
        self.xp=self.x.ctypes.data;self.pp=self.p.ctypes.data;self.op=self.r.ctypes.data
        # Refit from the velocities. All quantities are defined independently
        # of the current Gaia data. K is the stellar, positive RV semiamplitude.
        self.prange=(270.,400.)
        self.twidth=15.
        self.elo=0.;self.ehi=.99
        if 'phase' in tags:self.twidth=None
        if 'broad' in tags:self.prange=(100.,1500.)
        if 'focus' in tags:self.prange=(320.,345.);self.twidth=5.;self.elo=.5
        if 'dense' in tags:self.prange=(330.,333.);self.twidth=2.;self.elo=.8
        self.fixed='zero' in tags
        if self.fixed:self.npar=self.ng
    def decode(self,z):
        p=self.p
        if self.fixed:
            p[:5]=(1.,0.,0.,0.,0.);idx=0
        else:
            a,b=self.prange
            p[0]=a+(b-a)*z[0]
            p[1]=self.elo+(self.ehi-self.elo)*z[1]
            p[2]=(z[2]-.5)*(p[0] if self.twidth is None else 2.*self.twidth)
            p[3]=T*z[3]
            p[4]=math.exp(math.log(400.)*z[4])
            idx=5
        for j in range(self.ng):p[5+j]=.10*math.exp(math.log(1500.)*z[idx+j])
        return p
    def eval(self,z):
        p=self.decode(z)
        r=self.engine.wd_velocity(self.xp,len(self.x),self.ng,self.pp,self.op)
        if self.activity:
            i=self.names.index('HN')
            v=self.x[self.hn]
            w=1./(v[:,2]**2+p[5+i]**2)
            H=5.*self.a[self.hn];H-=np.average(H,weights=w)
            y=v[:,1]-prediction(v[:,0],p)
            G=1.+w@(H*H)
            r+=.5*((w*H@y)**2/G-math.log(G))
        return r
    def dense(self,z):
        p=self.decode(z)
        t,r,s,j=self.x.T
        pred=prediction(t,p)
        A=np.eye(self.ng)[j.astype(int)]
        C=np.diag(s**2+p[5+j.astype(int)]**2)
        if self.activity:C+=25.*np.outer(self.a,self.a)
        L=np.linalg.cholesky(C)
        g=np.linalg.solve(L,np.c_[A,r-pred])
        Q,R=np.linalg.qr(g[:,:-1]);off=np.linalg.solve(R,Q.T@g[:,-1])
        residual=g[:,-1]-g[:,:-1]@off
        z=-.5*(residual@residual+(len(t)-self.ng)*math.log(T))-np.log(abs(np.diag(R))).sum()-np.log(np.diag(L)).sum()
        return z,off
    def check(self,z):
        a=self.eval(z);b,o=self.dense(z)
        delta=abs(a-b)
        if not self.activity:delta=max(delta,np.max(abs(o-self.r[:self.ng])))
        assert delta<.0001,(self.case,a,b,delta)
        return delta
def prediction(t,p):
    per,e,t0,omega,K=p[:5]
    x=kepler(t,per,e,t0)
    den=1.-e*(x[:,0]+e)
    # True-anomaly form independent of the velocity derivative in C++.
    return K*(np.cos(omega)*(x[:,0]/den+e)-np.sin(omega)*x[:,1]/den)
def choose(t,p):
    n=len(p)
    m=T*((np.array(t)[None,:]-p[:,2,None])/p[:,0,None]+.5)
    m=m%T-np.pi
    e=p[:,1,None]
    x=m+.85*np.copysign(e,m)
    for _ in range(12):x-=(x-e*np.sin(x)-m)/(1.-e*np.cos(x))
    assert abs(x-e*np.sin(x)-m).max()<1.e-10
    den=1.-e*np.cos(x)
    return p[:,4,None]*(np.cos(p[:,3,None])*((np.cos(x)-e)/den+e)-np.sin(p[:,3,None])*(np.sqrt(1.-e**2)*np.sin(x))/den)
def vfile(c,r):return ROOTV/f'{c}_{r}.npz'
def vet(cases):
    out=[];rng=np.random.default_rng(89124)
    for c in cases:
        v=RV(c)
        a=rng.random((22,v.npar));a[0,:]=.998
        trial=[v.check(q) for q in a]
        if not v.fixed:
            p=np.stack([v.decode(q).copy() for q in a])
            y=choose(v.x[:,0],p)
            for q,x in zip(y,p):np.testing.assert_allclose(q,prediction(v.x[:,0],x),rtol=2.e-9,atol=5.e-8)
        out.append(dict(case=c,obs=len(v.x),sites=' '.join(v.names),peak=max(trial),tests=len(a),perspective=v.acc))
        print(out[-1],flush=True)
    write(HERE/'checkV.csv',out)
def one(c,r,live):
    v=RV(c);seed=nam(f'hip66074_rv_{c}_{r}');t=time.time()
    U,w,L,d=run_nested(v,live,r,seed)
    k=w>1.e-10
    U,w,L=U[k],w[k],L[k];w/=w.sum()
    rng=np.random.default_rng(seed+1)
    ck=max(v.check(x) for x in U[rng.choice(len(w),8,p=w)])
    d.update(case=c,rep=r,check=ck,ng=v.ng,sites=' '.join(v.names),nr=len(v.x),acc=v.acc)
    P=[];F=[]
    for u,l in zip(U,L):
        x=v.eval(u);assert abs(l-x)<1.e-7
        P.append(v.p.copy());F.append(v.r[:v.ng].copy())
    p=np.array(P);f=np.array(F)
    if not v.fixed:
        a=p[:,4]*p[:,0]*np.sqrt(1.-p[:,1]**2)/(1000.*T*KV)
        mass=minimum(.705,a,np.ones_like(a),p[:,0])
        for name,val in dict(P=p[:,0],e=p[:,1],t0=p[:,2]+V0,omega_star=p[:,3]*360./T,K=p[:,4],asini=a,
                             mas_sini=28.206*a,msini_edge=mass).items():qstats(d,name,w,val)
        d['p331']=w@(abs(p[:,0]-331.526)<.5)
        d['p311']=w@(abs(p[:,0]-310.9)<.5)
        d['p297']=w@(abs(p[:,0]-297.)<1.)
        d['pface_limit']=w@(mass>13.)
    for i,k in enumerate(v.names):
        qstats(d,k+'_jit',w,p[:,5+i]);qstats(d,k+'_off',w,f[:,i])
    d['seconds']=time.time()-t
    SV.mkdir(exist_ok=True);ROOTV.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(vfile(c,r),P=p,w=w,U=U,ll=L,F=f,logz=d['logz'])
    write(SV/f'RV_{c}_{r}.csv',[d]);print(c,r,d['logz'],d.get('P50','-'),d['seconds'],flush=True)
def main():
    cases=sys.argv[2].split(',')
    if sys.argv[1]=='check':return vet(cases)
    idx=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    one(cases[idx%len(cases)],idx//len(cases)+int(sys.argv[4]),int(sys.argv[3]))
if __name__=='__main__':main()
