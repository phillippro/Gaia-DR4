"""Independent off-event covariance fit and checks of the archival constraint.

Log-amplitudes and log-times are natural logs. The spectral exponent is linear.
Archival fluxes live in AB19 units. Each instrument/passband has its own intercept.
"""
from phot import *
from scipy.optimize import minimize
from scipy.special import softmax
from scipy.stats import qmc

KEYS=['sigma','tau','beta','colour','tc']
CENTER=np.array([np.log(.095),np.log(180.),.6,np.log(.013),np.log(40.)])
WIDTH=np.array([1.,1.25,.8,.9,.9])
BOUNDS=[(-4.8,-.35),(1.6,8.3),(-2,3),(-7.,-1.6),(0.,6.9)]
LAM=dict(g=480.,r=625.,i=780.,G=635.,z=870.,y=950.)
def unpack(x,kind='ou'):
    sig,tau,beta,col,tc=x
    return dict(sigma=np.exp(sig),tau=np.exp(tau),beta=beta,colour=np.exp(col),tc=np.exp(tc),kind=kind)
def pack(p):
    return np.array([p[k] if k=='beta' else np.log(p[k]) for k in KEYS])
class Archive:
    def __init__(self,before=False,kind='ou'):
        self.kind=kind
        a=rows('continuum_training.csv')
        assert all(abs(float(r['t']))>190 for r in a)
        if before:a=[r for r in a if float(r['t'])<0.]
        self.t,self.f,e=np.array([[float(r[k]) for r in a] for k in ['t','f','e']])
        self.n=len(a)
        b=self.b=np.array([r['band'] for r in a])
        group=np.array([r['inst']+'_'+r['band'] for r in a])
        pivot=dict(SET['pivot'],z=1.24,y=1.30)
        self.y=self.f-np.array([pivot[k] for k in b])
        self.noise=np.diag(e*e)+.35**2*np.equal.outer(group,group)
        self.same=np.equal.outer(b,b)
        self.dt=np.abs(np.subtract.outer(self.t,self.t))
        logwav=np.log(np.array([LAM[k]/625. for k in b]))
        self.sumlog=np.add.outer(logwav,logwav)
    def cov(self,x):
        loga,logt,beta,logb,logtc=x
        u=self.dt*np.exp(-logt)
        v=self.dt*np.exp(-logtc)
        amp=2*loga-beta*self.sumlog
        if self.kind=='matern':
            u*=np.sqrt(3.)
            term=np.exp(amp-u)
            corr=(1+u)*term
            deriv=term*u*u
        else:
            index=.7 if self.kind=='rough' else 1.
            if index!=1.:u=u**index
            corr=np.exp(amp-u)
            deriv=index*corr*u
        band=self.same*np.exp(2*logb-v)
        return self.noise+corr+band,(2*corr,deriv,-self.sumlog*corr,2*band,band*v)
    def objective(self,x,grad=True,prior=True):
        cov,terms=self.cov(x)
        L=cho_factor(cov,lower=True,check_finite=False)
        a=cho_solve(L,self.y,check_finite=False)
        val=.5*self.y@a+np.log(np.diag(L[0])).sum()
        if prior:val+=.5*np.sum(((x-CENTER)/WIDTH)**2)
        if not grad:return val
        w=cho_solve(L,np.eye(self.n),check_finite=False)-np.outer(a,a)
        g=.5*np.array([np.einsum('ij,ij',w,q) for q in terms])
        if prior:g+=(x-CENTER)/WIDTH**2
        return val,g
    def optimize(self):
        res=minimize(self.objective,CENTER+np.array([-.23,.2,-.22,-.2,.4]),jac=True,
                     method='L-BFGS-B',bounds=BOUNDS,options={'ftol':1.e-13,'gtol':1.e-6})
        if not res.success:raise RuntimeError(res.message)
        return res.x
    def hessian(self,x,h=1.e-4):
        a=np.column_stack([(self.objective(x+u)[1]-self.objective(x-u)[1])/(2*h)
                         for u in h*np.eye(5)])
        assert np.max(abs(a-a.T))<1.e-4
        return (a+a.T)/2

def run():
    records=[]
    for name in ['archive','before','rough','matern']:
        supplied=SET['kernels'][name]
        arc=Archive(name=='before',supplied['kind'])
        x=arc.optimize()
        fit=unpack(x,arc.kind)
        ref=pack(supplied)
        cost=arc.objective(x,False)
        delta=arc.objective(ref,False)-cost
        rel=np.max(abs(x-ref))
        print(name,arc.n,fit,'max dx',rel,'delta nll',delta,flush=True)
        assert rel<.02 and abs(delta)<.001
        records.append(dict(key=name,n=arc.n,first_day=min(arc.t),last_day=max(arc.t),
           nearest=min(abs(arc.t)),**fit,cost=cost,reference_cost_minus_refit=delta,max_param_shift=rel,
           max_gradient=np.max(abs(arc.objective(x)[1]))))
        write('covariance_refit.csv',records)
if __name__=='__main__':run()
