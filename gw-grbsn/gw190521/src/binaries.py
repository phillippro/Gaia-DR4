"""Static isolated binary lenses. Shape priors are ranges for a light-curve test, not event rates."""
from phot import *
import ctypes
from time import perf_counter
@lru_cache(None)
def engine(native=True):
    if native and (ROOT/'tmp/vbm.so').is_file():
        lib=ctypes.CDLL(str(ROOT/'tmp/vbm.so'))
        lib.curves.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_double]+[np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')]*3
        lib.curves.restype=None
        return lib.curves
    from VBMicrolensing import VBMicrolensing
    v=VBMicrolensing()
    def run(n,m,tol,p,t,o):
        v.Tol=tol;v.RelTol=tol/10.
        t=t.tolist()
        for i in range(n):o[i]=v.BinaryLightCurve(p[i].tolist(),t)[0]
    return run

def mag(p,t,tol=.0003,native=True):
    p=np.ascontiguousarray(p,float);t=np.ascontiguousarray(t,float)
    assert p.ndim==2 and p.shape[1]==7 and t.ndim==1
    out=np.empty((len(p),len(t)))
    if len(p):engine(native)(len(p),len(t),tol,p,t,out)
    return out

def ln(x,a,b):return np.log(a)+np.log(b/a)*x

def physical(x,wide=False):
    p=x[:,:7].copy()
    p[:,0]=ln(x[:,0],.25,3.5)
    p[:,1]=ln(x[:,1],.002,1.)
    # Reflection in the binary axis removes the duplicate half with negative impact.
    p[:,2]=1.3*x[:,2]
    p[:,3]=2*np.pi*x[:,3]
    p[:,4]=ln(x[:,4],.001,.24)
    p[:,5]=ln(x[:,5],6.,160.)
    if wide:
        p[:,2]=1.5*x[:,2]
        p[:,4]=ln(x[:,4],.0001,2.)
        p[:,5]=ln(x[:,5],3.,500.)
    p[:,6]=44.+(2*x[:,6]-1)*1.4*np.exp(p[:,5])
    return p

def alpha(x):
    return -.2+.5*ndtri(ndtr(-3.6)+(ndtr(2.4)-ndtr(-3.6))*x[:,-1])

def profiles():
    a=rows('binary_profiles.csv')
    p=np.array([[float(r[k]) for k in ['s','q','u0','alpha','rho','tE','t0']] for r in a])
    p[:,[0,1,4,5]]=np.log(p[:,[0,1,4,5]])
    return p,np.array([float(r['spectral_index']) for r in a])

class Binary:
    def __init__(self,ev,level=1,tol=.002,wide=False,joint=False):
        self.joint=joint
        self.wide=wide
        self.nd=Nodes(ev,level)
        self.tol=tol
        self.invalid=0
    def values(self,x):
        m=mag(physical(x,self.wide),self.nd.t,self.tol)
        bad=~np.isfinite(m).all(axis=1)|(np.min(m,axis=1)<.995)
        if bad.any():
            m[bad]=mag(physical(x[bad],self.wide),self.nd.t,min(.000025,self.tol*.1))
            bad=~np.isfinite(m).all(axis=1)|(np.min(m,axis=1)<.995)
            self.invalid+=bad.sum()
        m[bad]=1.
        return self.nd.collapse(m-1.)
    def logl(self,x,base):
        h=base*spectrum(alpha(x))[:,self.nd.bi]
        if self.joint:
            q,z,k=self.nd.stat(h,False)
            return integrate(q+k*k,z+k*self.nd.ev.Y,1.1)[0]
        q,z=self.nd.stat(h)
        return integrate(q,z,1.1)[0]

def check():
    ev=Event()
    p,f=profiles()
    for level in [2,1,0]:
        nd=Nodes(ev,level)
        v=mag(p,nd.t,.000025)
        vp=mag(p,nd.t,.000025,False)
        print('level',level,'implementation difference',np.max(abs(v-vp)))
        assert np.max(abs(v-vp))<.0003
        h=nd.colored(v-1,spectrum(f))
        q,z,k=nd.stat(h,False)
        print('train profile',np.round(.5*z**2/q,4),'joint',np.round(.5*(z+k*ev.Y)**2/(q+k*k),4))
        rng=np.random.default_rng(3)
        st=perf_counter()
        b=Binary(ev,level,.002)
        x=rng.random((250,8));l=b.logl(x,b.values(x))
        print('ms/curve',round(4*(perf_counter()-st),3),'max',l.max(),flush=True)
if __name__=='__main__':check()
