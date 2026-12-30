"""Check the angular sensitivity of Gaia's faint red control spectra.

All angular velocities here are trial instrumental contributions.
The geometrical sign is compared using the same orbital RV nuisance
parameters, velocity quadrature and proper line scale prior. Fit each
control separately. Ignore its pipeline velocities.
"""
from rvs_pixel import F,P,margin,rd,save
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp,ndtri
from scipy.stats import qmc
from numpy.polynomial.legendre import leggauss
from functools import lru_cache
from hashlib import sha256
import time,os,sys,ctypes as ct,zlib
import numpy as np
H=F/'reference/curves'
TMPL=['w21','gl752','gj406']
@lru_cache(1)
def compiled():
    m=ct.CDLL(str(P/'faint_sum.so'))
    f=m.project_rvs
    f.argtypes=[ct.c_int]*6+[ct.c_double]*2+[ct.c_void_p]*3
    f.restype=ct.c_int
    return f
def norm(z):
    return np.exp(z-logsumexp(z))
class Curve:
    def __init__(self,key):
        self.key=key
        self.meta=q=rd(H/f'{key}.csv')[0]
        file=H/f'{key}.npz'
        assert q['reduced']==sha256(file.read_bytes()).hexdigest()
        with np.load(file)as x:
            self.grid=x['grid'];self.step=np.diff(self.grid)[0]
            assert np.ptp(np.diff(self.grid))<1.e-9
            self.n=n=len(x['tid'])
            self.epochs=x['day']
            self.K=float(x['orbit_K']);self.shape=x['rv_shape']
            self.h=x['omega'];self.al=x['al'];self.model=x['model'];self.X=x['sky'];self.s=x['unc']
            v=x['center'][...,None]+x['scale'][...,None]*x['quantized']
        assert n==int(q['matched'])and n>=10 and v.shape==(3,2,n,len(self.grid))
        self.spline=CubicSpline(self.grid,v,axis=-1)
        self.coeff=np.ascontiguousarray(self.spline.c.transpose(2,3,4,1,0))
        self.check=0.
    def total(self,x,div=4,test=False):
        x=np.ascontiguousarray(x,dtype='d')
        gamma=np.arange(-180.,180.,self.step/div)+.5*self.step/div
        assert len(gamma)==120*div
        scores=np.zeros((len(x),3,2,len(gamma)))
        err=compiled()(len(x),6,self.n,len(self.grid)-1,len(gamma),div,
           self.step,gamma[0]-self.grid[0],self.coeff.ctypes.data,x.ctypes.data,scores.ctypes.data)
        assert err==0,(self.key,err,x[err-1].min(),x[err-1].max())
        assert np.min(scores[:,:,1])>0.
        if test:
            for j,k in [(0,3),(0,len(gamma)//2),(-1,0),(-1,-1)]:
                direct=self.spline(gamma[k]+x[j])
                val=np.einsum('abit->ab',direct*np.eye(self.n)[None,None])
                self.check=max(self.check,np.max(abs(val-scores[j,:,:,k])))
            assert self.check<1.e-6,self.check
        return scores,gamma
    def tracks(self,method,seed,power):
        k=self.K
        if method=='off':return np.zeros((1,self.n)),np.ones(1)
        if method=='nss':return np.array([-1.,1.])[:,None]*(k*self.shape),np.full(2,.5)
        width=2.*k+4.
        if method in ('range','range2'):
            q,w=leggauss(48 if method=='range'else 96)
            return width*q[:,None]*self.shape,w/2.
        assert method in ('position','free')
        u=qmc.Sobol(9,scramble=True,seed=seed).random_base2(power-1)
        t=ndtri(u[:,1:]);z=width*(2.*u[:,0]-1.)[:,None]*self.shape
        if method=='free':z+=1.5*(t[:,:2]@self.h.T)
        # Offset uncertainty in the 5-parameter solution used to
        # calibrate wavelength. Also let the colour coefficient vary.
        X=self.X.copy();X[:,-1]/=max(np.std(X[:,-1]),1.e-7)
        z+=.146*(t[:,2:]*np.array([3.,3.,1.5,1.5,2.,1.]))@X.T
        a=np.r_[z,-z]
        return a,np.full(len(a),1./len(a))
    def compute(self,tracks,weight,div):
        v=[];start=time.time()
        for j in range(0,len(tracks),128):
            val,g=self.total(tracks[j:j+128],div,test=(self.check==0.))
            v.append(margin(val[:,:,0],val[:,:,1]))
        s=np.concatenate(v)
        z=s+np.log(weight)[:,None,None]-np.log(len(g))
        L=logsumexp(z,axis=(0,2))
        out=[]
        for idx,label in enumerate(TMPL+['mean']):
            a=z[:,idx] if idx<3 else logsumexp(z,axis=1)-np.log(3.)
            q=logsumexp(a)
            p=np.exp(a-q);r=p.sum(axis=1);d=p.sum(axis=0)
            peak=g[d.argmax()]
            x=np.interp([.05,.5,.95],np.cumsum(d)-.5*d,g)
            out.append(dict(template=label,ln=q,peak=peak,ess=1./(r@r),top=max(r),
                boundary=d@(abs(g)>165.),gamma05=x[0],gamma50=x[1],gamma95=x[2],
                template_peak=np.max(norm(L)),winner=TMPL[np.argmax(L)],seconds=time.time()-start))
        return out
def run(tag,key,methods,div,power,rep):
    s=Curve(key)
    output=[];info=s.meta
    for method in methods:
        seed=zlib.crc32(f'fast0_{key}_{method}_{rep}'.encode())
        b,w=s.tracks(method,seed,power)
        for sky in (['observed','model'] if method in ('range','free')else ['observed']):
            x=s.al if sky=='observed'else s.model
            for k in ([-2,-1,0,1,2,3,4] if method=='range'else [-2,0,2]):
                alpha=.073*k
                rows=s.compute(b+alpha*x,w,div)
                label=dict(tag=tag,key=key,source_id=info['source_id'],bit=info['bit'],method=method,
                   rep=rep,seed=seed,div=div,power=power,nt=len(w),obs=s.n,valid=info['nRV'],snr=info['snr'],K=s.K,sky=sky,
                   alpha=alpha,calc=s.check,disp=np.std(x),maxvel=np.max(abs(b+alpha*x)))
                output.extend(dict(**label,**r)for r in rows)
                t=rows[-1]
                print(key,method,sky,alpha,*[round(t[k],5)for k in ('ln','ess','boundary','seconds')],flush=True)
    root=F/tag;root.mkdir(exist_ok=True)
    save(root/f'fit_{key}_{rep}.csv',output)
if __name__=='__main__':
    tag,ids,methods,div,power=sys.argv[1:6];ids=ids.split(',')
    r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(ids))
    run(tag,ids[i],methods.split(','),int(div),int(power),r)
