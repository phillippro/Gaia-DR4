"""Linear differential imaging, calibrated with copies of each star's off-axis PSF.

No orbital likelihood or absolute astrometry enters this reduction. Positions in
this module are Cartesian sky pixels, with x increasing WEST, y north. Temporal
weights are fitted in disjoint reference rings. For fixed weights, angular
differencing, convolution, and source superposition commute.
"""
import json, argparse
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, spline_filter, maximum_filter
from scipy.signal import fftconvolve
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize
from preview import grid, load, rot
from archive import OUT

RED=OUT/'science'
# Rounded broad search centres. Check the rest of the annulus for competing peaks.
R0={2015:515,2016:535,2017:565,2018:590,2019:620}
# Maire et al. 2021, table 4, for the coronagraphic configuration.
SCALE={'Y2':12.278,'Y3':12.278,'J2':12.249,'J3':12.246,'H2':12.250,
       'H3':12.244,'K1':12.258,'K2':12.253}
def pa(p):
    return np.rad2deg(np.arctan2(-p[...,0],p[...,1]))%360
def sky(r,theta):
    t=np.deg2rad(theta)
    return r*np.stack([-np.sin(t),np.cos(t)],axis=-1)
def to_sky(xy):
    return xy*np.array([-1.,1.])
def mad(x,axis=None):
    return np.median(abs(x-np.median(x,axis=axis,keepdims=True)),axis=axis)*1.4826

def quality(d,h,path):
    """Flag transient contamination in the astrometric ring, before searching."""
    x,y,r,_=grid(len(d[0])//2)
    roi=(r>34)&(r<58)
    if h['continuous']:
        with np.load(path) as f:
            p=f['spot_pars'][:,:,:2]-f['centers'][:,None,:]
            pos=(np.median(p,axis=0)-np.median(f['record'][:,4:6],axis=0))*[1.,h['stretch']]
        for u,v in pos:roi&=np.hypot(x-u,y-v)>8
    a=d[:,roi];res=a-np.median(a,axis=0)
    scale=mad(res,axis=0)
    return np.max(abs(res)/np.maximum(scale,np.median(scale)),axis=1)
def template(psf,w,width=1.):
    x,y,r,a=grid((psf.shape[0]-1)//2)
    # Avoid fitting the noisy outskirts. A tapered empirical PSF acts as the
    # spatial template. The derivative of a Gaussian suppresses red spatial noise.
    p=psf*np.clip((8*w-r)/(3*w),0,1)
    p=np.pad(p,6)
    def high(z):return z-gaussian_filter(z,width*w)
    kern=high(high(p))[::-1,::-1]
    response=fftconvolve(p,kern,mode='same')
    kern/=response[response.shape[0]//2,response.shape[1]//2]
    response=fftconvolve(p,kern,mode='same')
    return p,kern,response
def spatial(d,kern):
    return fftconvolve(d,kern[None],mode='same',axes=(1,2))
def precision(f,vary,method):
    """Constrained temporal precision with a flat prior on static speckles."""
    n=len(f)
    Z=f[:,vary].copy()
    Z-=np.mean(Z,axis=0)
    # Winsorise variations of the temporal response between resolution elements.
    amp=np.sqrt(np.mean(Z**2,axis=0))
    Z/=np.clip(amp,.5*np.median(amp),2*np.median(amp))
    C=Z@Z.T/Z.shape[1]
    if method=='mean':
        Q=np.eye(n)
    elif method.startswith('kl'):
        ev,u=np.linalg.eigh(C)
        u=u[:,-int(method[2:]):]
        Q=np.eye(n)-u@u.T
    else:
        ridge={'base':.30,'wide':.30,'narrow':.30,'first':.30,'last':.30,'spec':.30,'uncut':.30,'weak':1.0,'strong':.08}[method]
        Q=np.linalg.inv(C+ridge*np.diag(np.diag(C)))
    w=Q.sum(0)
    W=Q-np.outer(w,w)/w.sum()
    return W/np.trace(W)

def smooth_other(data,reference,h,h2):
    # A deliberately separate spectral-differential diagnostic. Re-sample the
    # simultaneous beam to match the speckle pattern. Methane absorption is
    # expected to attenuate the longer wavelength H3 channel.
    l=(len(data[0])-1)//2
    x,y,r,_=grid(l)
    ratio=h2['wavelength']*SCALE[h['band']]/h['wavelength']/SCALE[h2['band']]
    ref=np.array([map_coordinates(z,[y*ratio+l,x*ratio+l],order=3) for z in reference])
    r0=R0[int(h['night'][:4])]/SCALE[h['band']]
    region=(r>r0-17)&(r<r0+17)&(abs(r-r0)>8)
    a=data-gaussian_filter(data,(0,2,2));b=ref-gaussian_filter(ref,(0,2,2))
    beta=np.sum(a[:,region]*b[:,region],1)/np.sum(b[:,region]**2,1)
    return data-ref*beta[:,None,None]

class Filter:
    def __init__(self,path,method='base'):
        d,ang,psf,h=load(path)
        self.info=h;self.method=method
        self.scale=SCALE[h['band']]
        self.r0=R0[int(h['night'][:4])]/self.scale
        self.w=h['wavelength']
        self.l=(d.shape[1]-1)//2
        self.cut=h['continuous'] and method!='uncut'
        if method=='spec':
            ref,ang2,_,h2=load(path.parent/(h['night']+'_'+str(1-h['channel'])+'.npz'))
            assert np.allclose(ang2,ang)
            d=smooth_other(d,ref,h,h2)
        self.quality=quality(d,h,path) if method!='spec' else quality(load(path)[0],h,path)
        self.use=self.quality<=20.
        if method=='raw':
            self.use[:]=True
            method='base'
        if self.use.mean()<.80:raise ValueError('excessive transient flags')
        d=d[self.use];ang=ang[self.use]
        if method in ('first','last'):
            sel=slice(len(d)//2) if method=='first' else slice(len(d)//2,None)
            d=d[sel];ang=ang[sel]
        self.ang=ang
        self.c=np.cos(np.deg2rad(ang));self.s=np.sin(np.deg2rad(ang))
        self.p,self.kernel,self.response=template(psf,self.w,{'wide':1.65,'narrow':.66}.get(method,1.))
        self.r_spline=spline_filter(self.response)
        z=spatial(d,self.kernel)
        x,y,r,_=grid(self.l)
        reference=(abs(r-self.r0)>8)&(abs(r-self.r0)<18)
        if h['continuous']:
            with np.load(path) as f:
                # Same four diffraction spots in each registered exposure.
                p=f['spot_pars'][:,:,:2]-f['centers'][:,None,:]
                shifts=np.median(f['record'][:,4:6],axis=0)
                self.spots=(np.median(p,axis=0)-shifts)*[1.,h['stretch']]
            for u,v in self.spots:
                reference&=np.hypot(x-u,y-v)>10
        self.W=precision(z,reference,method)
        self.apply(z)
    def apply(self,z):
        n,l,_=z.shape
        b=(self.W@z.reshape(n,-1)).reshape(z.shape)
        self.coeffs=np.array([spline_filter(f) for f in b])
    def rotate(self,p):
        a=p[...,0,None];b=p[...,1,None]
        return a*self.c+b*self.s,b*self.c-a*self.s
    def weights(self,centers):
        x,y=self.rotate(centers)
        a=np.ones_like(x)
        if self.cut:
            for u,v in self.spots:
                a*=np.hypot(x-u,y-v)>8.
        norm=np.sum(a*np.diag(self.W),axis=-1,keepdims=True)
        if np.min(norm)<.2:raise ValueError('insufficient unmasked time')
        return a/norm
    def score(self,points,wt=None,coeffs=None):
        # W has already been applied to the detector frames. Sum samples taken
        # along the rotated track. Fix the spot exclusions within each fit stamp.
        x,y=self.rotate(points)
        if wt is None:wt=self.weights(points)
        out=np.zeros_like(x[...,0])
        if coeffs is None:coeffs=self.coeffs
        for i,img in enumerate(coeffs):
            out+=map_coordinates(img,[self.l+y[...,i],self.l+x[...,i]],order=3,prefilter=False)*wt[...,i]
        return out
    def predict(self,centers,delta,weights):
        # Linear response to unit-flux sources along complete detector tracks.
        # The off-diagonal terms include self-subtraction by temporal weighting.
        # Retain the full asymmetric PSF, including negative filtering lobes.
        x,y=self.rotate(centers)
        u,v=self.rotate(delta)
        L=(len(self.response)-1)//2
        nr=len(delta)
        out=np.empty((len(centers),nr))
        for k in range(len(centers)):
            dx=x[k,:,None]-x[k]
            dy=y[k,:,None]-y[k]
            i,j=np.where((np.hypot(dx,dy)<15)&(weights[k,:,None]!=0))
            fact=self.W[i,j]*weights[k,i]
            X=dx[i,j]+L;Y=dy[i,j]+L
            a=map_coordinates(self.r_spline,[Y+v[:,i],X+u[:,i]],order=3,prefilter=False)
            out[k]=a@fact
        return out
    def search(self):
        x,y,r,a=grid(self.l)
        roi=(r>self.r0-6)&(r<self.r0+6)
        q=np.stack([x[roi],y[roi]],axis=-1)
        s=np.full(r.shape,-np.inf)
        s[roi]=self.score(q)
        local=(s==maximum_filter(s,size=5))&roi
        sector=roi&(a>30)&(a<49)&(abs(r-self.r0)<4.)
        best=np.unravel_index(np.where(sector,s,-np.inf).argmax(),s.shape)
        center=np.array([x[best],y[best]])
        outrank=np.sum(s[local]>s[best])
        return center,int(outrank)+1,s
def fit_stamps(a,t):
    # Local matched-response maximum with a cubic interpolant in sky pixels.
    n=len(t)
    out=[]
    for im in a.reshape(-1,n,n):
        f=RectBivariateSpline(t,t,im)
        j,i=np.unravel_index(im.argmax(),im.shape)
        def fun(p):
            y,x=p
            return -f.ev(y,x),-np.array([f.ev(y,x,dx=1),f.ev(y,x,dy=1)])
        r=minimize(fun,[t[j],t[i]],jac=True,bounds=[(t[0],t[-1])]*2,method='L-BFGS-B',options={'ftol':1.e-12})
        out.append([r.x[1],r.x[0],-r.fun])
    return np.array(out)
def stamps(f,centers,step=.60,lim=5):
    t=np.arange(-lim,lim+1)*step
    dx,dy=np.meshgrid(t,t)
    delta=np.stack([dx.ravel(),dy.ravel()],axis=-1)
    wt=f.weights(centers)
    pts=centers[:,None]+delta
    samples=f.score(pts,wt[:,None,:])
    return samples,delta,t,wt
def localize(f,center):
    q=np.asarray(center,dtype=float)[None,:]
    for _ in range(2):
        a,d,t,wt=stamps(f,q,step=.4,lim=5)
        fit=fit_stamps(a,t)[0]
        q+=fit[:2]
    k=f.predict(q,np.zeros((1,2)),f.weights(q))[0,0]
    return q[0],fit[2]/k,k
def observe(path,method='base',inject=False):
    f=Filter(path,method)
    center,rank,img=f.search()
    q,amp,k=localize(f,center)
    r=np.linalg.norm(q);theta=pa(q)
    # Controls at approximately one resolution element spacing, excluding +/- 3 elements.
    n=int(2*np.pi*r/(2.35*f.w))
    angles=theta+np.arange(3,n-2)*(360./n)
    p=sky(r,angles)
    wt=f.weights(p)
    raw=f.score(p,wt)
    kvals=f.predict(p,np.zeros((1,2)),wt)[:,0]
    control=raw/kvals
    sigma=control.std(ddof=1)*np.sqrt(1+1/len(p))
    sn=(amp-control.mean())/sigma
    out=dict(night=f.info['night'],band=f.info['band'],method=method,n=len(f.ang),rank=rank,score=sn,amp=amp,throughput=k,
        scale=f.scale,angle_deg=theta,separation_mas=r*f.scale,mjd=f.info['mean_mjd'],en_mas=to_sky(q*f.scale).tolist(),
        rejected=np.where(~f.use)[0].tolist(),quality=f.quality.tolist(),n_controls=len(p),relative_noise=sigma,control_pa=angles.tolist(),control_flux=control.tolist(),n_unmasked=int(np.sum(f.weights(q)>0)))
    label=path.stem+'_'+method
    print(label,f.info['band'],'r=%.2f PA=%.3f flux=%.2f throughput=%.3f t=%.2f rank=%d unmasked=%d'%(out['separation_mas'],theta,amp,k,sn,rank,out['n_unmasked']),flush=True)
    if inject:
        a,d,t,wt=stamps(f,p)
        added=f.predict(p,d,wt)
        fit=fit_stamps(a+amp*added,t)
        e=to_sky(fit[:,:2])*f.scale
        bias=e.mean(0)
        out.update(shift_en_mas=e.tolist(),bias_en_mas=bias.tolist(),cov_mas2=np.cov(e.T).tolist(),
                   n_edge=int(np.sum(np.max(abs(fit[:,:2]),axis=1)>t[-1]-.01)),disp68_mas=np.percentile(e,[16,84],axis=0).tolist())
        print(label,'bias mas',bias.round(2),'sd mas',np.std(e,axis=0,ddof=1).round(2),'at boundary',out['n_edge'],flush=True)
        np.savez(RED/(label+'_control.npz'),weights=wt,stamps=a,injected=added,deltas=d,fit=fit)
    if method in ('base','spec'):np.savez(RED/(label+'_map.npz'),response=img,location=q,normalization=sigma*k)
    (RED/(label+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dates',nargs='*');p.add_argument('--methods',nargs='+',default=['base'])
    p.add_argument('--inject',action='store_true')
    args=p.parse_args()
    RED.mkdir(parents=True,exist_ok=True)
    for method in args.methods:
        for path in sorted((OUT/'outputs').glob('20*.npz')):
            if not args.dates or any(k in path.stem for k in args.dates):observe(path,method,args.inject)
