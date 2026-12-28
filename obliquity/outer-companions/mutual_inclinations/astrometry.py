"""Physical orbit likelihood. Inputs are 7 unit hypercube coordinates, no RVs."""
import ctypes as ct, time
from common import *
from arcs import model_inputs,JUP
P_DIR=R/'draws'
P_DIR.mkdir(exist_ok=True)
LIB=ct.CDLL(str(Path('orbit_kernel.so').resolve()))
FUN=LIB.evaluate_orbits
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
FUN.argtypes=[ct.c_int,arr,ct.c_int,arr,arr,arr];FUN.restype=None
class Orbit:
    def __init__(self,st,o,rho=0.,max_period=40.,mass_min=.1,mass_max=80.,emax=.85):
        self.s=st;self.o=o;self.rho=rho
        q=o['q'];y=o['z'];n=len(y)
        assert q.shape==(n,7)
        ids=o['ids']
        nc=np.bincount(ids)
        base=np.eye(n)/(1-rho)
        coef=rho/((1-rho)*(1-rho+nc*rho))
        W=base-(ids[:,None]==ids[None,:])*coef[ids]
        L=np.linalg.cholesky(W).T
        B=np.linalg.qr(L@q)[0]
        z=L@y;z=z-B@(B.T@z)
        p=L.T@B
        ends=np.r_[np.diff(ids)>0,True]
        self.A=np.ascontiguousarray(np.column_stack([o['t'],o['E']/o['s'],o['N']/o['s'],L.T@z,p,ends*coef[ids]]))
        low=max(.6,5*st['period_d']/365.25)
        self.conf=np.array([np.log(low),np.log(max_period/low),np.log(mass_min),np.log(mass_max/mass_min),
                            st['star_msun'],1000/st['dist_pc'],z@z,1./(1-rho),emax])
        self.L=L; self.B=B;self.z=z
    def __call__(self,x):
        x=np.ascontiguousarray(x,dtype=np.float64)
        assert x.ndim==2 and x.shape[1]==7
        r=np.empty(len(x))
        FUN(len(self.A),self.A,len(x),x,self.conf,r)
        assert np.isfinite(r).all()
        return r
    def convert(self,x):
        a=self.conf
        return np.column_stack([np.exp(a[0]+x[:,0]*a[1]),a[8]*x[:,1],2*x[:,2]-1,np.exp(a[2]+x[:,3]*a[3]),
                      2*np.pi*((x[:,4]-x[:,5])%1),2*np.pi*x[:,5],2*np.pi*x[:,6]])
    def signal(self,x):
        # Reference Kepler solver by bisection, projected separately from compiled kernel.
        P,e,ci,m,phase,w,node=self.convert(x).T
        M=(phase+2*np.pi*self.o['t'][:,None]/P)%(2*np.pi)
        lo=M-e;hi=M+e
        for _ in range(50):
            md=.5*(lo+hi);mask=(md-e*np.sin(md)>M)
            hi=np.where(mask,md,hi);lo=np.where(mask,lo,md)
        X=np.cos(md)-e;Y=np.sqrt(1-e**2)*np.sin(md)
        a=np.cos(w)*X-np.sin(w)*Y;b=ci*(np.sin(w)*X+np.cos(w)*Y)
        da=a*np.cos(node)-b*np.sin(node);db=a*np.sin(node)+b*np.cos(node)
        amp=1000/self.s['dist_pc']*m*JUP*(P/(self.s['star_msun']+m*JUP))**(2/3)
        return (da*self.o['E'][:,None]+db*self.o['N'][:,None])*amp/self.o['s'][:,None]
    def check(self,x):
        r=self(self.unmod(x));y=self.L@(self.o['z'][:,None]-self.signal(x))
        res=y-self.B@(self.B.T@y)
        ref=-.5*(len(y)-7)*np.log(np.sum(res*res,axis=0)/(self.z@self.z))
        err=np.max(abs(ref-r))
        assert err<1.e-5,err
        return err
    @staticmethod
    def unmod(x):return np.column_stack([x[:,:4],x[:,4:]%1])
def basic():
    g=np.random.default_rng(893)
    for h,r,s,o,p,_ in model_inputs():
        if h not in ('HD 39091','TOI-1130','HAT-P-11','HAT-P-7'):continue
        for rho in (0.,.25):
            model=Orbit(s,o,rho)
            x=g.random((512,7));x[:60,1]=1.;x[:60,3]=1.
            err=model.check(x)
            t=time.perf_counter();pt=time.process_time();ll=model(g.random((10000,7)))
            print(h,rho,round(time.perf_counter()-t,2),round(time.process_time()-pt,3),err,ll.max(),flush=True)
if __name__=='__main__':basic()
