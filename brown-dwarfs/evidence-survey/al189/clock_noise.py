"""Does AL 189 require motion that is specifically Keplerian?

Compare a time-correlated error on Gaia B with its physical binary orbit
using exactly the same A, Ks and B data and priors on the background.
An oscillator fit to B's measured projections, confined to one instrument,
can be a real uncatalogued binary or a calibration effect. No origin is
assigned by this experiment.
"""
from model import *
from fit import qtile
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss
import sys,time
laws='zero coherent damped random scalar common harmonic scan fixed'.split()
def quad(k,order,b):
    x,w=leggauss(order);u=.5*x+.5
    J=logrange(u,*( (.001,.7) if k=='A' else (.01,6.) ))
    z,l,off=projector(b['x'],b['d'],b['g'])
    y=z@b['y'];p=z@b['pf']
    v=1./(1.+l[None,:]*J[:,None]**2)
    base=off+.5*np.log(v).sum(axis=1)+np.log(.5*w)-.5*v@(y*y)
    if k=='RV':return logsumexp(base)
    return base,v@(y*p),v@(p*p)
class Clock:
    def __init__(self,tag,law,order=120):
        (A,B,R),_=data(tag)
        self.law=law
        self.Z,l,off=projector(B['x'],B['d'],B['g'])
        self.l=l;self.r=np.column_stack([self.Z@B['y'],self.Z@B['pf']])
        self.off=off+quad('RV',order,R)+.5*np.log(TAU)
        self.L,self.g,self.h=quad('A',order,A)
        self.N=B['n'] if law!='common' else len(B['y'])
        self.v=self.Z[:,:self.N]
        use=np.arange(self.N)
        self.t=t=B['t'][use];self.dt=abs(t[:,None]-t)
        self.psi=p=np.arctan2(B['u'][use],B['v'][use])
        self.H=np.cos(p[:,None]-p)
        self.names=['jitter']
        if law!='zero':self.names+=['amplitude']
        if law not in ('zero','fixed'):self.names+=['period']
        if law=='damped':self.names+=['cycles']
        self.dim=len(self.names)
    def transform(self,u):
        x=logrange(u,.03,14.)
        if self.dim>2:x[2]=logrange(u[2],300.,2000.)
        if self.dim>3:x[3]=logrange(u[3],.3,10.)
        return x
    def cov(self,x):
        if self.law=='zero':return
        P=2.*YEAR if self.law=='fixed' else x[2]
        if self.law in ('damped','random'):
            a=self.dt/P
            b=(np.exp(-a/x[3])*np.cos(TAU*a) if self.law=='damped' else
               (1.+np.sqrt(3.)*a)*np.exp(-np.sqrt(3.)*a))
            return self.v@(b*(self.H*x[1]**2))@self.v.T
        t=self.t*TAU/P
        phase=np.array([np.cos(t),np.sin(t)])
        if self.law=='harmonic':
            phase=np.vstack([phase,.4*np.cos(2.*t),.4*np.sin(2.*t)])/np.sqrt(1.16)
        if self.law!='scalar':
            h=self.psi*(3. if self.law=='scan' else 1.)
            phase=np.vstack([phase*np.cos(h),phase*np.sin(h)])
        a=(self.v@phase.T)*x[1]
        return a@a.T
    def __call__(self,x):
        d=1.+self.l*x[0]**2
        K=self.cov(x)
        if K is None:
            a=self.r.T@(self.r/d[:,None])
            logdet=np.log(d).sum()
        else:
            K.flat[::len(K)+1]+=d
            L=cholesky(K,lower=True,check_finite=False,overwrite_a=True)
            logdet=2.*np.log(L.diagonal()).sum()
            M=solve_triangular(L,self.r,lower=True,check_finite=False);a=M.T@M
        g=self.g+a[0,1];h=self.h+a[1,1]
        return self.off-.5*(logdet+a[0,0])+logsumexp(self.L+.5*(g*g/h-np.log(h)))
def compare():
    rng=np.random.default_rng(5848);checks=[]
    for tag in ['base','gaia']:
        x,w=leggauss(84)
        u=(x+1.)*.5
        # Independent stellar and RV quadrature on the C++ evaluator at
        # identical priors. It suffices to integrate each axis in turn
        # because the velocity intercept does not couple to parallax.
        main=Model(tag,0);w=np.log(.5*w)
        for j in (.03,.25,3.,6.,13.):
            u0=main.transform(np.array([.5,.5,.5]));u0[1]=j;l0=main(u0)
            a1=[main(np.array([a,j,u0[2]])) for a in logrange(u,.001,.7)]
            r1=[main(np.array([u0[0],j,a])) for a in logrange(u,.01,6.)]
            ref=logsumexp(w+a1)+logsumexp(w+r1)-l0
            c=Clock(tag,'zero')
            test=c([j]);assert abs(ref-test)<2e-6,(ref,test)
            checks.append(dict(data=tag,law='zero',level=j,maxerr=abs(test-ref)))
        # Confirm agreement for every kernel with a direct Gaussian model
        # in the complete original set of observation coordinates.
        for law in laws[1:]:
            c=Clock(tag,law);d=Clock(tag,law,order=216);err=[]
            for n in range(18):
                t=c.transform(rng.random(c.dim));a=c(t);b=d(t)
                assert abs(a-b)<1e-7,(a,b)
                M=c.cov(t);P=t[2] if len(t)>2 else 2.*YEAR
                y=c.dt/P
                r=(np.cos(TAU*y) if law!='random' else (1.+3**.5*y)*np.exp(-3**.5*y))
                if law=='harmonic':r=(r+.16*np.cos(2*TAU*y))/1.16
                if law=='damped':r*=np.exp(-y/t[3])
                if law!='scalar':r*=np.cos((c.psi[:,None]-c.psi)*(3 if law=='scan' else 1))
                r*=t[1]**2
                diff=abs(M-c.v@r@c.v.T).max()
                assert diff<1e-7
                A,B,R=data(tag)[0];V=B['d']+B['g']*t[0]**2
                V[:c.N,:c.N]+=r
                z,_,off=projector(B['x'],V,np.zeros_like(V))
                yy=z@B['y'];h=z@B['pf']
                f=d.L-.5*(yy@yy);m=d.g+h@yy;j=d.h+h@h
                ref=off+quad('RV',216,R)+.5*np.log(TAU)+logsumexp(f+.5*(m*m/j-np.log(j)))
                err.append(max(abs(ref-a),abs(b-a),diff))
            assert max(err)<5e-7,(law,max(err))
            checks.append(dict(data=tag,law=law,level=18,maxerr=max(err)))
    save(PARENT/'clock_checks.csv',checks)
    print('checked',len(checks),max(x['maxerr'] for x in checks))
def run(tag,law,rep):
    import dynesty
    seed=536843+10000*TAGS.index(tag)+100*laws.index(law)+rep
    clock=Clock(tag,law);n=560+25*rep
    t=time.time()
    alg='rwalk' if rep%2==0 else 'rslice'
    ns=dynesty.NestedSampler(clock,clock.transform,clock.dim,nlive=n,sample=alg,bound='multi',rstate=np.random.default_rng(seed),walks=28,slices=5)
    ns.run_nested(dlogz=.045,print_progress=False)
    a=ns.results;w=np.exp(a.logwt-logsumexp(a.logwt))
    row=dict(tag=tag,law=law,rep=rep,seed=seed,live=n,algorithm=alg,logz=a.logz[-1],error=a.logzerr[-1],
             calls=np.sum(a.ncall),ess=1./(w@w),sec=time.time()-t)
    for k,v in zip(clock.names,a.samples.T):
        row.update({k+h:p for h,p in zip(['05','16','50','84','95'],qtile(v,w))})
    save(PARENT/('clock_%s_%s_%d.csv'%(tag,law,rep)),[row]);print(row)
PARENT=Path(__file__).resolve().parent
if __name__=='__main__':
    if sys.argv[1]=='check':compare()
    else:
        tags=sys.argv[1].split(',');ll=sys.argv[2].split(',')
        rep,k=divmod(int(sys.argv[3]),len(tags)*len(ll))
        a,b=divmod(k,len(ll));run(tags[a],ll[b],rep)
