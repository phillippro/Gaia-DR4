"""A common blind-injection experiment for six resolved systems.
Use the real Gaia observing angles and times. The linearized nuisance fit is
reprojected for every trial. Never treat a simulated statistic as an observation.
"""
from pathlib import Path
from projected import *
import sys,time
from scipy.linalg import block_diag,null_space
from scipy.stats import qmc
from scipy.special import ndtr
from verify import epoch
sys.path.insert(0,str(R.parent/'wide'))
import wide,model
keys=('j1559','j1633','g1048','m1510','al189','k1')
trials=(20.,72.14,100.,300.,365.25,500.,730.5,900.)
def known(m,p,k,x):
    # First-order change of all four independently fitted TI constants plus
    # period, eccentricity and phase. Damping any of the derivatives by a
    # catalogue uncertainty would count the published orbit twice.
    t,u,v=[m.dat[k][r] for r in ('t','u','v')]
    def fun(a):
        z=epoch(t,a[0],a[2],-TAU*a[1]/a[0])[0]
        return np.column_stack([u*z[0],u*z[1],v*z[0],v*z[1]])
    H=fun(p)
    delta=np.diag([.005,.005,1.e-5])
    J=[(fun(p+d)-fun(p-d))@x/(2*d.sum()) for d in delta]
    return np.column_stack([H,*J])
def priors(n,setting):
    if n not in NAMES:
        j='4' if setting=='lean' else '0'
        s,=[r for r in read(R/'gaia_summary.csv') if r['pair']==n and r['model']==j]
        if n=='al189':
            g=[model.block(c,'gaia') for c in 'AB'];M=.0675
            jit=[float(s['J_'+c]) for c in 'AB']
            assert all(not np.any(a['ir']) for a in g)
        else:
            g=[wide.sky(n,'gaia',k) for k in range(2)]
            jit=[float(s['Jsky'+c]) for c in 'AB']
            M=np.mean(wide.star(n,1,'full'))
        for a in g:a.update(V=a['d'],J=a['g'],X=a['x'])
        pi=float(s['pi'])
    else:
        m=Fit(n,'gaia',0)
        p=[r for f in R.glob('orbit_%s_gaia_0_*.csv'%n) for r in read(f)]
        assert p
        def q(x):return np.median(col(p,x+'_50'))
        jit=[q('J0'),q('J1')];pi=q('pi');M=q('MB')
        g=m.dat
        c=np.array([q(x) for x in ['B0','G0','A0','F0']])
        g[0]['X']=np.column_stack([g[0]['X'],known(m,np.array([q(h) for h in ('P0','T0','e0')]),0,c)])
        depth=q('depth')
        for k,r in enumerate(g):
            h=r['acc']*((1.-depth**2)**1.5)*(q('MB') if k==0 else -q('MA'))
            r['y']-=h
    return g,M,pi,jit
class Projection:
    def __init__(self,n,setting,over=5,corr=0.):
        g,M,pi,jitter=priors(n,setting)
        self.g=g;self.M=M;self.pi=pi
        self.a=dict(pair=n,case=setting,nA=len(g[0]['t']),nB=len(g[1]['t']),JA=jitter[0],JB=jitter[1],pi=pi,MB=M*MJ)
        cat=lambda k:np.concatenate([q[k] for q in g])
        t,u,v=map(cat,['t','u','v'])
        if setting=='free_acc':
            for h in g:
                h['X']=np.column_stack([h['X'],(h['t']/Y)**2*h['u'],(h['t']/Y)**2*h['v']])
        X=np.column_stack([block_diag(*(q['X'] for q in g)),cat('pf')])
        C=block_diag(*(q['V']+r*r*q['J'] for q,r in zip(g,jitter)))
        if corr:
            assert n in NAMES and abs(corr)<1.
            g1,g2=[groups(a['t']) for a in g];allg=groups(t)
            k=len(g1);assert len(set(g1))==len(set(allg[:k])) and len(set(g2))==len(set(allg[k:]))
            hit=np.abs(t[:k,None]-t[k:])<5./86400.
            cross=corr*jitter[0]*jitter[1]*(.30*(allg[:k,None]==allg[k:])+.7*hit)
            C[:k,k:]=cross;C[k:,:k]=cross.T
        self.C=C
        L=cholesky(C,lower=True);W=solve_triangular(L,np.eye(len(C)),lower=True)
        H=null_space((W@X).T).T@W
        assert len(H)==len(t)-X.shape[1]
        assert np.max(abs(H@X))<2.e-7 and np.max(abs(H@C@H.T-np.eye(len(H))))<5.e-8
        self.y=H@cat('y');self.H=H;self.t=t;self.u=u;self.v=v
        self.masks=[np.arange(len(t))<len(g[0]['t']),np.arange(len(t))>=len(g[0]['t'])]
        f=np.linspace(.001,.1,1+int(np.ceil(.099*np.ptp(t)*over)))
        self.period=1./f
        self.a.update(nfreq=len(f),over=over,ndof=len(H),chi=self.y@self.y)
        angle=TAU*t[None,:]*f[:,None];co=np.cos(angle);si=np.sin(angle)
        R0=np.stack([u*co,u*si,v*co,v*si],axis=2)
        mats=[]
        for mask in self.masks:
            A=H@(mask[None,:,None]*R0)
            q,r=np.linalg.qr(A)
            assert min(np.abs(np.diagonal(r,axis1=1,axis2=2)).ravel())>1.e-7
            mats.append(q.transpose(0,2,1))
        self.mat=np.stack(mats)
        # Validate the projected statistics against an explicit refit.
        D=W@X;b=W@cat('y')
        self.err=0.
        for j in range(2):
            for i in [0,len(f)//2,-1]:
                aug=np.column_stack([D,W@(self.masks[j][:,None]*R0[i])])
                r=b-aug@np.linalg.lstsq(aug,b,rcond=None)[0]
                delta=self.a['chi']-r@r
                self.err=max(self.err,abs(delta-np.sum((self.mat[j,i]@self.y)**2)))
        assert self.err<1.e-5,self.err
        self.a['err']=self.err
    def scan(self,z):
        return (z@self.mat.reshape(-1,len(self.y)).T).reshape(len(z),2,len(self.period),4)
    def peaks(self,score):
        a=np.einsum('ijkh,ijkh->ijk',score,score)
        i=a.argmax(axis=2)
        return a.max(axis=2),self.period[i]
    def null(self,i,N,seed):
        rng=np.random.default_rng(seed+i*631)
        x=[];p=[]
        for b in range(0,N,128):
            y=rng.normal(size=(min(N-b,128),len(self.y)))
            g,q=self.peaks(self.scan(y))
            x.append(g);p.append(q)
        return np.concatenate(x),np.concatenate(p)
    def motion(self,n,P,seed):
        u=qmc.Sobol(5,seed=seed,scramble=True).random_base2(int(np.log2(n)))
        assert len(u)==n
        phi,e,c,o,w=(u*np.array([TAU,.75,2.,TAU,TAU])).T;c-=1.
        x,y=epoch(self.t[None,:],P,e[:,None],phi[:,None])[0]
        rot=lambda a:(np.cos(a[:,None]),np.sin(a[:,None]))
        b,d=rot(w);xx=x*b-y*d;yy=c[:,None]*(y*b+x*d)
        b,d=rot(o)
        pos=self.u*(b*xx-d*yy)+self.v*(b*yy+d*xx)
        return [(pos*mask)@self.H.T for mask in self.masks]
    def scale(self,P,q):
        return self.pi*(self.M*(1.+q)*(P/Y)**2)**(1/3)*q/(1.+q)
    def trials(self,P,threshold,N,seed):
        rng=np.random.default_rng(seed)
        true_motion=self.motion(N,P,seed+753)
        alphas=[('q001',.001),('q010',.01),('q030',.03),('q100',.1)]
        alphas+=[('m%d'%m,m/(self.M*MJ)) for m in (1,3,5)]
        # Attributed to A, the sky sign is reversed to preserve B-A.
        S=np.column_stack([np.linalg.norm(v,axis=1) for v in true_motion])
        gap=np.linalg.norm(true_motion[1]+true_motion[0],axis=1)
        count=np.zeros((len(alphas),2,6))
        for b in range(0,N,96):
            noise=self.scan(rng.normal(size=(min(N-b,96),len(self.y))))
            for true in (0,1):
                q0=self.scan(true_motion[true][b:b+96]*(1. if true else -1.))
                for j,(_,q) in enumerate(alphas):
                    h,p=self.peaks(noise+q0*self.scale(P,q))
                    best=h.argmax(axis=1)
                    significant=h.max(axis=1)>threshold
                    correct=best==true
                    close=abs(p[:,true]/P-1.)<.1
                    count[j,true]+=np.array([significant,significant&correct,significant&correct&close,
                         significant&~correct,correct,close]).sum(1)
        out=[]
        for j,(name,q) in enumerate(alphas):
            a=self.scale(P,q)
            u=dict(**self.a,period=P,scale=name,m=q*self.M*MJ,q=q,alpha=a,threshold=threshold,n=N,
                  fixed_vs0_A=ndtr(.5*a*S[:,0]).mean(),fixed_vs0_B=ndtr(.5*a*S[:,1]).mean(),
                  fixed_AB=ndtr(.5*a*gap).mean())
            for k in (0,1):
                for i,l in enumerate(('power','site','period','wrong','preferred','periodonly')):
                    u['AB'[k]+'_'+l]=count[j,k,i]/N
            out.append(u)
        return out
def run(n,setting,over=5,small=False):
    t0=time.time();u=Projection(n,setting,over)
    print(u.a,flush=True)
    seed=1457165+keys.index(n)*190
    N=512 if small else 8192
    obs,per=u.peaks(u.scan(u.y[None]))
    a,b=u.null(0,N,seed);c,d=u.null(1,N,seed)
    cut=np.quantile(a.max(1),.99);signal=obs.max();tail=(1+np.sum(c.max(1)>=signal))/(N+1.)
    row=dict(**u.a,ntrain=N,nval=N,cut=cut,false=np.mean(c.max(1)>cut),p_observed=tail,
                A=obs[0,0],B=obs[0,1],PA=per[0,0],PB=per[0,1],
                chanceA=np.mean(c[:,0]>cut),chanceB=np.mean(c[:,1]>cut))
    print(row,flush=True)
    if small:return
    out=[]
    for i,P in enumerate(trials):
        out.extend(u.trials(P,cut,1024,seed+424+i))
        print(P,time.time()-t0,flush=True)
    suffix=n+'_'+setting+'_'+str(over)+'.csv'
    save(R/('null_'+suffix),[row]);save(R/('injected_'+suffix),out)
if __name__=='__main__':
    if sys.argv[1]=='test':
        for n in keys:run(n,'fitted',5,True)
    else:
        i=int(sys.argv[1]);run(keys[i%len(keys)],sys.argv[2].split(',')[i//len(keys)],int(sys.argv[3]))
