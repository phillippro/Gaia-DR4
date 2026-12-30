"""Correlated pointing error for stellar images and B centroid data.

The measurements are not duplicated. The common random translation of
the two images on A at a visit is drawn jointly with its calibration.
Condition the 0.2 mas floor in B's published-centroid reduction on that
translation, for simultaneous scans only. The slope and residual variance
are those of a bivariate normal. The sign of the local coordinate is
checked and both correlation signs are explored.
"""
from host_link import *
from conditional_satellite import orbit as trial_orbit
from arc_search import harmonic
class Match:
    def __init__(self,A,B,rng):
        self.A=A;self.B=B
        a=A.a;c=a.c;n=a.n
        i,j=np.where(abs(a.t[:,None]-B.t)*Y*86400.<20.)
        assert len(i)==len(set(i))==len(set(j))==(100 if a.code=='h23'else 119)
        assert A.m.V.shape==(2*n,n) and max(abs(A.m.V[n:]).ravel())<1.e-8
        T=A.m.V[:n]
        assert np.max(abs(T@T.T-np.eye(n)))<1.e-8
        self.i=i;self.j=j
        self.cos=np.sum(a.U[i]*B.U[j],axis=1)
        assert self.cos.min()>.9999
        self.dt=abs(a.t[i]-B.t[j])*Y*86400.
        self.U=T
        self.z=rng.standard_normal((A.N,n))
        self.noise=rng.normal(size=A.N)*np.sqrt(c.inv[4,4])
        self.models={}
    def primary(self,x):
        # x is a displacement, held fixed in all the sensitivity tests.
        A=self.A;c=A.a.c
        bar=A.inner+(x@A.m.K)@A.m.V
        eta=(-A.Q*bar+np.sqrt(A.Q)*self.z)@self.U.T
        plx=A.a.p[4]+c.mu[4]-(A.x+x)@c.M[4]-eta@c.M[4,:A.a.n]+self.noise
        shift=(x@A.m.K)@A.m.V
        gain=-A.gradient@x-.5*x@A.m.K@x+(A.Q*(A.inner+.5*shift))@shift
        delta=(shift*A.Q)@(self.U.T@c.M[4,:A.a.n])-c.M[4]@x
        if np.any(x):
            d,p=A.change(np.broadcast_to(x,A.x.shape))
            assert max(max(abs(d-gain)),max(abs(delta-(p[:,4]-A.r0[:,4]))))<2.e-6
        e=np.zeros((len(eta),self.B.n))
        e[:,self.j]=.2*eta[:,self.i]/A.j[:,None]
        # Direct conditional precision in the original AL coordinates.
        check=0.;n=A.a.n
        for k in (0,89,503):
            y=(A.x[k]+x)@A.m.K+A.m.g
            Q=np.linalg.inv(np.eye(n)/A.j[k]**2+A.m.K[:n,:n])
            check=max(check,max(abs(Q@y[:n]-(A.Q[k]*bar[k])@self.U.T)),
                      np.max(abs(Q-(self.U*A.Q[k])@self.U.T)))
        assert check<1.e-7
        return plx,e,gain,check
    def noise_model(self,rho):
        B=self.B
        if abs(rho) not in self.models:
            v=B.sigma**2;v[self.j]-=(rho*.2)**2
            assert min(v)>0.
            self.models[abs(rho)]=Linear(B.linear.A,np.sqrt(v),.025,12.,.20,44)
        return self.models[abs(rho)]
    def conditional(self,parallax,e,rho):
        return self.B.u-(parallax-self.B.plx)[:,None]*self.B.pf-e*rho

def metric(s,name,d):
    k=logsumexp(s);w=np.exp(s-k)
    d[name]=k-np.log(len(s))
    d[name+'_ess']=1./(w@w);d[name+'_peak']=max(w)
    return w
def run(tag,source,code,form,rep,power,extra):
    N=1<<power
    seed=zlib.crc32(f'{code}_{rep}_shared'.encode())
    rng=np.random.default_rng(seed)
    A=Primary(source,code,form,rep,N,rng);a=A.a
    key='w'+code[1:]
    B=Companion(a,key,nj=44);B.m=50.
    rv=Doppler(key)
    L=(rv.score(-A.d['frac'][:,None]*velocity(A.d['h'],a.plx,rv.t)) if rv.n else np.zeros(N))
    pair=Match(A,B,rng)
    q=np.zeros(2*a.n)
    cases=[('refit161' if 'hold161'in form else ('refit82' if 'hold82'in form else 'none'),q)]
    if key=='w30' and '--importance'in sys.argv:
        z=next(r for r in rd(WIN/'hScan'/f'search_{code}_fixed_base.csv')if r['side']=='2')
        x=np.array([float(z['x'+str(i)])for i in range(4)])
        q=np.r_[np.zeros(a.n),harmonic(a.t*Y,a.U,1./float(z['P']))[0]@x]
        cases.append(('fixed161',q))
    lab=dict(key=key,tag=tag,code=code,form=form,source=source,seed=seed,n=N,rep=rep,nA=a.n,nB=B.n,nrv=rv.n,
        simultaneous=len(pair.i),max_sec=max(pair.dt),min_cos=min(pair.cos),reference=A.test)
    U=qmc.Sobol(7,seed=seed).random_base2(power+extra)
    x=U.reshape(-1,N,7)
    for u in x:rng.shuffle(u)
    reports=[]
    for name,q in cases:
        p,e,gain,c=pair.primary(q)
        jobs={}
        for rho in [0.,.4,.8,-.4,-.8]:
            l=pair.noise_model(rho);nu=pair.conditional(p,e,rho)
            l0=logsumexp(l.terms(nu),axis=1)
            if rho==0.:assert max(abs(l0-B.value(p)))<2.e-6
            test=l.test(nu[:26])
            jobs[rho]=(l,nu,l0+gain+L,test)
        for law in ('high','broad'):
            vals={rho:[]for rho in jobs}
            for u in x:
                fast=trial_orbit(B,u,law)[0]*p[:,None]
                for rho,(l,nu,ln,err)in jobs.items():
                    vals[rho].append(logsumexp(l.terms(nu-fast),axis=1)+gain+L)
            for rho,(l,nu,ln,err)in jobs.items():
                r=dict(**lab,law=law,condition=name,rho=rho,draws=len(U),error=max(err,c))
                w=metric(ln,'null',r)
                z=np.array(vals[rho])
                metric(logsumexp(z,axis=0)-np.log(len(z)),'B',r)
                metric(z.ravel(),'allB',r)
                assert abs(r['B']-r['allB'])<1.e-7
                qstats(r,'pi',p,w);qstats(r,'j',A.j,w)
                r['ln_B0']=r['B']-r['null']
                r['gain']=logsumexp(gain+L)-logsumexp(L)
                r['null_change']=logsumexp(ln)-logsumexp(jobs[0.][2])
                print(form,name,law,rho,r['ln_B0'],r['null_change'],r['B_ess'],r['error'],flush=True)
                reports.append(r)
    d=WIN/tag;d.mkdir(exist_ok=True)
    save(d/f'pointing_{code}_{form}_{rep}.csv',reports)
if __name__=='__main__':
    tag,source,codes,forms,power,extra=sys.argv[1:7]
    jobs=list(product(codes.split(','),forms.split(',')))
    rep,k=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(jobs))
    run(tag,source,*jobs[k],rep,int(power),int(extra))
