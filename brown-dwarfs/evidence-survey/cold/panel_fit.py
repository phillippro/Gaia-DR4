"""Does a comparable unrelated bright star with a long baseline fake
the fixed angular velocity prediction for HIP 54597? Hipparcos and Gaia
have different noise covariances. The Gaia jitter does not affect Hipparcos.
"""
from field_stress import *
W=N/'hip14';sid='5452634262730082176'
def prepare_data(pilot):
    meta={x['id']:x for x in rd(W/'summary.csv')if x.get('px','')}
    ref=next(x for x in rd(P/'input/perspective.csv')if x['source_id']==sid)
    meta[sid]=dict(**ref,hip='54597',sol='5',rank=0,distance=0.,dG=0.,dc=0.)
    g=defaultdict(list);h=defaultdict(list)
    for r in rd((N/'unique.csv')if pilot else (W/'times.csv'))+rd(N/'targets.csv'):
        if r['source_id']in meta:g[r['source_id']].append(r)
    for r in rd(W/'series.csv')+rd(P/'hip/series.csv'):
        if r['accepted']=='0':continue
        key=sid if r['key']=='w14'else r['key']
        if key in meta:h[key].append(r)
    allv=[]
    for k,v in meta.items():
        if len(g[k])<20:continue
        assert len(h[k])>10
        allv.append((k,v,sorted(g[k],key=lambda r:float(r['t'])),h[k]))
    return sorted(allv,key=lambda z:int(z[1]['rank']))
class Mixed:
    def __init__(self,A,D,y,C,ng):
        U=np.linalg.qr(A,mode='complete')[0][:,A.shape[1]:]
        H=np.linalg.cholesky(U.T@C@U)
        B=solve_triangular(H,U.T,lower=True)
        var,R=np.linalg.eigh(B[:,:ng]@B[:,:ng].T)
        assert var.min()>-1.e-7
        self.var=np.maximum(var,0.)
        self.r=R.T@(B@y)
        self.X=R.T@(B@D)
        self.true=(A,D,y,C,ng)
    def fixed(self,q,floor,steps):
        j,lw=grid(steps)
        var=1.+self.var[None,:]*(j[:,None]+floor**2)
        b=lw-.5*(np.log(var)+self.r[None,:]**2/var).sum(1)
        pos=(1./var)@(self.X*self.r[:,None])
        neg=(.5/var)@(self.X[:,:,None]*self.X[:,None,:]).reshape(len(self.r),-1)
        l=b-logsumexp(b)
        chunks=[]
        for t in range(0,len(q),1024):
            z=q[t:t+1024]
            delta=z@pos.T-(z[:,None,:]*z[:,:,None]).reshape(len(z),-1)@neg.T
            chunks.append(logsumexp(l+delta,axis=1))
        return np.concatenate(chunks)
    def check(self,q,floor,n):
        # Independent covariance and linear parameter integral at a fixed
        # orientation and three jitter values.
        A,D,y,C,ng=self.true
        dif=[]
        for sig in [.006,.035,.60]:
            S=C.copy()
            S[np.arange(ng),np.arange(ng)]+=sig**2+floor**2
            y2=np.c_[y,y[:,None]-D@q.T]
            R=solve_triangular(np.linalg.cholesky(S),np.c_[A,y2],lower=True)
            Q,_=np.linalg.qr(R[:,:A.shape[1]])
            p=R[:,A.shape[1]:];x=p-Q@(Q.T@p)
            r=self.r[:,None]-self.X@q.T
            v=1.+self.var*(sig**2+floor**2)
            u=-.5*(x*x).sum(0)
            test=-.5*((r*r-self.r[:,None]**2)/v[:,None]).sum(0)
            dif.append(abs(test-u[1:]+u[0]).max())
        return max(dif)
def design(a,g,h,cl,law):
    generous=law.endswith('gen')
    gaia=law.startswith('gaia')
    if gaia:h=[]
    ng=len(g);nh=len(h)
    def col(k,tag=None):return np.array([float(r[k])for r in g]+[float(r[tag or k])for r in h])
    t,u,v,pf,y,s=(col('t'),col('u'),col('v'),col('pf'),col('y'),col('scaled','s'))
    c=np.r_[[float(r['colour'])for r in g],np.zeros(nh)]
    f=np.c_[u,v,u*t/Y,v*t/Y,c,pf]
    init=np.linalg.lstsq(f[:ng],y[:ng],rcond=None)[0]
    pi=float(a.get('parallax','')or init[5]);rv=float(a.get('radial_velocity')or 0.)
    d=1.-rv*(t*86400./149597870.7)*(pi/1000.)/206264.806247
    A=np.c_[u,v,u*t*d/Y,v*t*d/Y,c,pf*d]
    B=.5*np.c_[u*(t/Y)**2,v*(t/Y)**2]
    D=roll(t,cl,d,u,v)
    acc=.08 if 'loose'in law else .00008
    y=y-A@init
    C=np.diag(s*s)
    if nh:
        nu=.44 if generous else .22;pos=2. if generous else 1.;add=1. if generous else .6
        t1=np.array([float(r['year']) for r in h]);assert abs(t[ng:]/Y+26.25-t1).max()<1.e-9
        P=np.c_[u[ng:],v[ng:]]
        R=np.c_[pos*P,nu*P*t1[:,None]]
        C[ng:,ng:]+=R@R.T+np.eye(nh)*add**2
    C+=B@B.T*acc**2
    return Mixed(A,D,y,C,ng),dict(nG=ng,nH=nh,floor=acc,pm_E=init[2],pm_N=init[3],px=pi,rv=rv,
            g_err=np.median(s[:ng]),hip_err=np.median(s[ng:])if nh else '',mean_acc=abs(d[0]-1.))
def run(pilot,split,index,kind):
    main=next(r for r in rd(N/'clocks.csv')if r['field']=='w14'and r['clock']=='main')
    rv=rv14(main)
    inputs=prepare_data(pilot)
    logs=[]
    for j,(k,a,g,h) in enumerate(inputs):
        if j%split!=index:continue
        for law in ['gaia','gaia_loose','joint','joint_loose','joint_loose_gen']:
            obj,y=design(a,g,h,main,law)
            out=dict(source_id=k,hip=a['hip'],sol=a['sol'],rank=a['rank'],distance=a['distance'],target=int(k==sid),
                     scenario=law,**y)
            orientation(out,obj,rv,[(.025,'025'),(.08,'080')])
            print(k,law,len(g),len(h),out['physical025'],out['change025'],out['direct_check'],flush=True)
            logs.append(out)
    dest=W/kind;dest.mkdir(exist_ok=True)
    if logs:save(dest/f'panel_{index:02d}.csv',logs)
if __name__=='__main__':
    tag=sys.argv[1]
    run(tag=='pilot',int(sys.argv[2]),int(os.getenv('SLURM_ARRAY_TASK_ID','0')),tag)
