"""Blind future RV tests at feasible dates, no inherited measured RV points.

Use the posterior only to generate possible truths. Each search is blind
to the orbital parameters, the host and the calibration errors previously
inferred for the two older nights. A second statistic frees the amplitude
of each star's noise covariance. Include aliases and failed host assignments.
"""
from keck_pool import *
from klike import orbit_rv,tcb,L_B,check_rv
from scipy.linalg import solve_triangular,block_diag
from collections import defaultdict
PL=BASE/'design';SIM=PL/'trials'
# RMS values per block, in km/s. The two channels share a common
# nightly shift in addition to their own nightly and independent noise.
NOISE={'quiet':(.35,.15,.25,.15,.12),'main':(.50,.20,.50,.35,.20),
       'rough':(.50,.20,.65,1.25,.20),'faint':(.60,.25,1.,.65,.25)}
def calendar(style,n):
    rows=[r for r in vl.read(PL/f'slots_{n}.csv')if r['style']==style]
    assert len(rows)==n
    t=tcb(np.array([float(r['bjd'])for r in rows]))
    k=np.array([int(r['day'])for r in rows])
    return t,k
def covariance(k,trial):
    wa,ja,wb,jb,c=NOISE[trial]
    N=len(k);U=(k[:,None]==k[None,:]).astype(float)
    C=block_diag(wa**2*np.eye(N)+ja**2*U,wb**2*np.eye(N)+jb**2*U)
    return C+c**2*np.tile(U,(2,2))
def whiten(X,C):
    L=np.linalg.cholesky(C)
    W=solve_triangular(L,np.eye(len(X)),lower=True)
    Q,R=np.linalg.qr(W@X,mode='complete')
    S=Q[:,X.shape[1]:].T@W
    assert max(abs(S@X).ravel())<1.e-8
    assert np.max(abs(S@C@S.T-np.eye(len(S))))<1.e-7
    return S
def trig(t,f):
    theta=T*(t-t.mean())[:,None]*f[None,:]
    return np.stack((np.sin(theta),np.cos(theta)),axis=2).transpose(1,0,2)
def kernel(W,Z):
    # Projection onto a circular sine and cosine at each trial frequency.
    # Exposure averaging is a common positive factor in both columns.
    Q,R=np.linalg.qr(W@Z)
    assert np.min(abs(np.diagonal(R,axis1=1,axis2=2)))>1.e-10
    X=Q.transpose(0,2,1)@W
    return X.reshape(-1,X.shape[-1])
def evaluate(B,y,den=None):
    z=((y@B.T)**2).reshape(len(y),-1,2)
    v=z[:,:,0]+z[:,:,1]
    j=np.argmax(v,axis=1)
    g=v[np.arange(len(v)),j]
    if den is not None:
        # Unknown independent scale of each covariance. Under Gaussian
        # noise the fixed-frequency explained fraction is Beta(1,(df-2)/2).
        # Transform to the same marginal tail probability on A and B.
        s,rank=den
        g=-(rank-2.)*np.log(np.maximum(1.e-14,1.-np.minimum(1.,g/s)))
    return g,j
class Search:
    def __init__(self,t,k,noise):
        self.k=k;self.n=n=len(t);self.t=t;self.D=width=np.ptp(t)
        self.f=f=np.linspace(1./40.,2.,int(np.ceil(1.975*width*8.))+1)
        C=self.C=covariance(k,noise)
        self.L=np.linalg.cholesky(C)
        self.chan=(slice(0,n),slice(n,n*2))
        u=np.ones(n);self.Xa=u[:,None];self.Xb=np.c_[u,(t-t.mean())/width]
        X=self.X=block_diag(self.Xa,self.Xb)
        W=whiten(X,C);T0=trig(t,f);Z=np.zeros_like(T0)
        F1=np.concatenate((T0,Z),axis=1);F2=np.concatenate((Z,T0),axis=1)
        self.K=kernel(W,F1),kernel(W,F2)
        self.ind=[]
        self.labels=['fixed']
        if n>=6:
            self.labels.append('free')
            for g,M in zip(self.chan,(self.Xa,self.Xb)):
                a=whiten(M,C[g,g])
                self.ind.append((a,kernel(a,T0)))
        self.check([F1,F2])
    def check(self,Z):
        test=np.random.default_rng(467).normal(size=(5,2*self.n))
        L=self.L
        def cost(x):
            A=solve_triangular(L,x,lower=True);y=solve_triangular(L,test.T,lower=True)
            b=np.linalg.lstsq(A,y,rcond=None)[0]
            return ((y-A@b)**2).sum(axis=0)
        a=cost(self.X)
        for j in range(2):
            for f in (0,len(self.f)//2,len(self.f)-1):
                g=cost(np.c_[self.X,Z[j][f]])
                v=(test@self.K[j][2*f:2*f+2].T)**2
                assert max(abs(v.sum(axis=1)-a+g))<1.e-6
            if self.ind:
                W,k=self.ind[j];d=test[:,self.chan[j]]
                B=trig(self.t,self.f[:1])[0]
                x=np.linalg.lstsq(W@B,W@d.T,rcond=None)[0]
                q=((W@d.T-W@B@x)**2).sum(axis=0)
                delta=((W@d.T)**2).sum(axis=0)-q
                assert max(abs(delta-((d@k[:2].T)**2).sum(axis=1)))<1.e-6
    def scan(self,x):
        scores=defaultdict(list);f=self.f
        for start in range(0,len(x),256):
            y=x[start:start+256]
            for j in range(2):
                v,i=evaluate(self.K[j],y);scores['fixed'+str(j)].append(np.c_[v,f[i]])
                if self.ind:
                    W,K=self.ind[j];d=y[:,self.chan[j]]
                    s=np.sum((d@W.T)**2,axis=1)
                    v,i=evaluate(K,d,(s,W.shape[0]));scores['free'+str(j)].append(np.c_[v,f[i]])
        return {lab:np.stack([np.vstack(scores[lab+str(j)])for j in range(2)],axis=1)for lab in self.labels}
def RV(t,p,site):
    if site=='A':
        # Two five-minute reference exposures around the 90-min B visit.
        avg=0.
        for a in (-50.,50.):
            avg+=.5*orbit_rv(t+a/1440./(1.-L_B),np.full(len(t),5./1440./(1.-L_B)),p)
        return avg
    return orbit_rv(t,np.full(len(t),90./1440./(1.-L_B)),p)
class Model:
    def __init__(self,t,k,trial,rep):
        self.t=t;self.k=k;self.N=len(t);self.count=trial;self.rep=rep
    def proposal(self,b,law):
        sample='plan'if b in ('sub','smallA')else 'final'
        # Same test draws across calendars. Separate subsets for replicated trials.
        count=self.count;j=self.rep*count
        assert j+count<=65536
        active,site=OPS[b]
        keys=['sign','L','fraction','bK','m1']
        if site:keys+=['B','Bmass']
        if active:keys+=['A','Amass']
        with np.load(PICK/f'{sample}_{b}_{law}.npz')as z:v={k:z[k][j:j+count]for k in keys}
        return v
    def signal(self,b,law,rng,phase=False,control=False):
        v=self.proposal(b,law);t=self.t
        active,site=OPS[b]
        # Keep the long binary even in the null. An arbitrary intercept
        # and linear drift in B are removed by the subsequent blind search.
        o=(v['sign']*(v['fraction']-v['bK']))[:,None]*RV(t,v['L'],'B')
        x=np.zeros_like(o);y=x.copy();pa=pb=np.zeros(len(o))
        if active:
            p=v['A'];pa=p[:,0]
            if phase:p[:,2]=rng.random(len(p))-.5
            x=RV(t,p,'A')
        if site:
            p=v['B'];pb=p[:,0]
            if phase:p[:,2]=rng.random(len(p))-.5
            y=RV(t,p,'B')*((1.-v['bK']if site==1 else v['bK'])[:,None])
        if control:
            assert site==1 and not active
            # An equal but opposite short RV curve on the star, as a
            # pure localization control with the same velocity scale.
            x=-y;y=x*0.;pa=pb;pb=pa*0.
        return np.c_[x,y+o],np.c_[pa,pb],v,o
    def orbit(self,v,mass,P,t0):
        M=v['m1']
        a=((M+mass)/J*(P/Y)**2)**(1./3.)
        e=np.minimum(.5,1.-3.*RJ/a)*t0[:,0]
        p=np.c_[P,e,t0[:,1]-.5,a*mass/(M+mass),2.*t0[:,2]-1.,T*t0[:,3:5]]
        g=v['L'][:,3]*(1.-v['L'][:,1])/(a*(1.+e))
        y=RV(self.t,p,'B')*(1.-v['bK'][:,None])
        return y,g
def decision(result,limit,period,timespan):
    n=len(result);host=np.argmax(result[:,:,0],axis=1)
    q=result[np.arange(n),host];detect=q[:,0]>limit
    P=period[np.arange(n),host];present=period>0.
    f=1./np.where(P>0.,P,1.);delta=abs(q[:,1]-f)
    correct=(P>0.)&detect
    local=correct&(delta<.5/timespan)
    precise=local&(abs(1./q[:,1]/np.where(P>0.,P,1.)-1.)<.05)
    other=detect&(P==0.)&np.any(present,axis=1)
    alias=correct&~local&((abs(delta-1.)<.5/timespan)|(abs(q[:,1]+f-1.)<.5/timespan)|
                        (abs(delta-2.)<.5/timespan)|(abs(q[:,1]+f-2.)<.5/timespan))
    return dict(any=detect,selectA=detect&(host==0),selectB=detect&(host==1),location=correct,
                wrong=other,recovered=local,exact=precise,daily=alias,otherAlias=correct&~local&~alias)
def add(rows,meta,tag,score,cut,p,span,keep=None,subgroup='all'):
    n=len(p)
    choose=np.ones(n,bool)if keep is None else keep
    if not choose.any():return
    for method,a in score.items():
        v=dict(**meta,method=method,signal=tag,subset=subgroup,n=int(choose.sum()),threshold=cut[method])
        r=decision(a,cut[method],p,span)
        v.update({k:int(z[choose].sum())for k,z in r.items()})
        rows.append(v)
def trial(tag,style,n,noise,ncal,nval,ntest,rep,depth):
    timer=time.time()
    t,k=calendar(style,n)
    plan=style+str(n)
    s=Search(t,k,noise)
    seed=nam(f'blind_plan_{tag}_{plan}_{noise}_{rep}')
    rng=np.random.default_rng(seed)
    q=Model(t,k,ntest,rep)
    meta=dict(tag=tag,plan=plan,style=style,slots=n,nights=len(set(k)),noise=noise,rep=rep,seed=seed,
        span=s.D,nfreq=len(s.f),cal=ncal)
    def errors(m):return rng.normal(size=(m,2*n))@s.L.T
    rows=[];limits={}
    baseline=s.scan(errors(ncal))
    for method,arr in baseline.items():
        x=arr[:,:,0].max(axis=1)
        limits[method]=np.sort(x)[int(np.ceil(.99*(ncal+1)))-1]
    add(rows,meta,'validation',s.scan(errors(nval)),limits,np.zeros((nval,2)),s.D)
    print(plan,noise,'calibrated',limits,'seconds',time.time()-timer,flush=True)
    errors0=errors(ntest)
    tests=[('planet','s15','post'),('planet','hhalf','mix'),('planet','sky','pre'),('planet','s15','uniform'),
           ('star','s15','star'),('faint','s15','faint'),('ratio','s15','fraction'),('sub','hhalf','sub'),
           ('planet','s15','mirror'),('zero','s15','long')]
    if depth=='deep':tests+=[('both','s15','both'),('planet','drift','drift'),('planet','analog','analog')]
    for b,law,label in tests:
        signal,p,v,long=q.signal(b,law,rng,label=='uniform',label=='mirror')
        res=s.scan(signal+errors0)
        add(rows,meta,label,res,limits,p,s.D)
        if label in ('post','mix','pre','star','sub','faint'):
            P=p.max(axis=1)
            for a,c in [(.5,2.),(2.,5.),(5.,10.),(10.,20.),(20.,40.)]:
                add(rows,meta,label,res,limits,p,s.D,(P>=a)&(P<c),f'P{a:g}-{c:g}')
        if label=='long':
            jump=np.zeros_like(signal);jump[:,n:]=5.*(t>np.median(t))
            spike=np.zeros_like(signal)
            spike[:,n:]=5.*(k[None]==rng.choice(k,ntest)[:,None])
            ld=np.abs(t[:,None]-t[None,:])
            correlated=np.zeros_like(signal)
            correlated[:,n:]=rng.normal(size=(ntest,n))@np.linalg.cholesky(np.exp(-ld/2.)*1.5**2).T
            for extra,check in [(jump,'setup5'),(spike,'single5'),(correlated,'OU')]:
                add(rows,meta,check,s.scan(signal+errors0+extra),limits,p,s.D)
            # Independent, controlled mass tests around the bright component.
            if depth=='deep':
                z=rng.random((ntest,6));P=.5*80.**z[:,0]
                for mass in (1.,3.,6.,10.):
                    y,guard=q.orbit(v,mass,P,z[:,1:])
                    res=s.scan(signal+errors0+np.c_[0.*y,y])
                    values=np.c_[0.*P,P]
                    for lo,hi in ((.5,40.),(.5,2.),(2.,10.),(10.,40.)):
                        keep=(P>=lo)&(P<hi)&(guard>=5.)
                        add(rows,meta,f'inj{mass:g}',res,limits,values,s.D,keep,'all'if hi/lo==80. else f'P{lo:g}-{hi:g}')
    SIM.mkdir(exist_ok=True)
    write(SIM/f'{tag}_{plan}_{noise}_{rep}.csv',rows)
    print('complete',plan,noise,len(rows),time.time()-timer,flush=True)
def main():
    tag,style,bud,err,ncal,nval,ntest,depth=sys.argv[1:9]
    a=list(product(style.split(','),map(int,bud.split(',')),err.split(',')))
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    trial(tag,*a[j],int(ncal),int(nval),int(ntest),rep,depth)
if __name__=='__main__':main()
