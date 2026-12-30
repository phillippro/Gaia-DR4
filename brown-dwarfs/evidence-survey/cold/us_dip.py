"""Differential motion-matched K2 photometry in a field with two sources.

Always begin with one set of pixels. Hold out a time interval when
predicting each image from other measurements at similar pointings.
Estimate the change in B relative to A using the PRF at the physical
separation. Also retain total flux. An eclipse in A and one in B can be
distinguished by combining differential flux and total flux.
"""
from us_pixels import *
from scipy.spatial import cKDTree
from scipy.ndimage import median_filter
from scipy.special import ndtr
from scipy.sparse import csr_matrix
from scipy.signal import lombscargle
from itertools import combinations_with_replacement
class LombScargle:
    """Fractional gain from a constant plus an unweighted sine and cosine."""
    def __init__(self,t,x):
        self.t=t-np.mean(t);self.x=x-np.mean(x);self.ss=self.x@self.x
    def power(self,f,method=None):
        v=[]
        for a in np.array_split(np.atleast_1d(f),int(np.ceil(np.size(f)/200))):
            z=2.*np.pi*a[:,None]*self.t[None]
            X=np.stack([np.cos(z),np.sin(z)],axis=2)
            X-=X.mean(1,keepdims=True)
            H=X.transpose(0,2,1);w=H@self.x
            v.append(np.einsum('fi,fij,fj->f',w,np.linalg.inv(H@X),w)/self.ss)
        return np.concatenate(v)if np.ndim(f)else v[0][0]
MODES=['core','loose','position','roll','extended','focus','light','centre','near','wide','instant','blur','spline','null4','null6','null10','shield','rich','indep','deep','partial']
def ma(x):
    return np.percentile(x,[5.,50.,95.])
def med(x,axis=None):return np.nanmedian(x,axis=axis)
def center(x,axis=None):return x-np.median(x,axis,keepdims=True)
def fitfield(d,aper=3.7):
    x=d['x'];y=d['y'];z=d['F']
    a=d['A']
    plane=np.c_[np.ones(len(x)),(x-a[0])/4.,(y-a[1])/4.]
    dist=np.hypot(x-a[0],y-a[1])
    edge=dist>4.;E=plane[edge]
    sky=z[:,edge]@np.linalg.pinv(E).T
    for i in range(3):
        res=z[:,edge]-sky@E.T
        sd=np.maximum(2.,mad(res,1))[:,None]
        W=1./(1.+(.5*res/sd)**2)
        A=W[:,:,None]*E[None,:,:]
        sky=(np.linalg.inv(E.T@A)@(A.transpose(0,2,1)@z[:,edge,None]))[:,:,0]
    y0=z-sky@plane.T
    S=dist<=aper
    tot=y0[:,S].sum(1)
    return y0,tot,S,sky
def features(x,y,d,model):
    # State of the PSF, inferred without relying on the catalogue flux
    # ratio. Exclude pixels strongly sensitive to B for the core fit.
    xx=d['x'];yy=d['y'];A=d['A']
    I=(xx>=4)&(xx<=7)&(yy>=4)&(yy<=6)
    if model=='near':I&=(xx<6)|(yy<6)
    J=(xx>=3)&(xx<=8)&(yy>=3)&(yy<=6)
    if model in ('null4','null6','null10','shield','partial','deep'):
        # Project out the companion response before calculating any
        # features, to avoid using the sought flux as a pointing proxy.
        B=x['PB']
        norm=np.einsum('ij,ij->i',B,B)
        y=y-B*(np.einsum('ij,ij->i',B,y)/norm)[:,None]
    if model in ('shield','indep'):
        J&=(yy<=5)|(xx<=4);I&=(yy<=5)|(xx<=4)
    X=y[:,I]
    s=X.sum(1);T=X/s[:,None];Q=y[:,J]/s[:,None]
    u=T@xx[I];v=T@yy[I]
    width=np.sum(T*((xx[I]-u[:,None])**2+(yy[I]-v[:,None])**2),axis=1)
    if model=='position':z=d['pos']
    elif model=='roll':z=x['c'][:,2:4]
    elif model=='light':z=np.c_[u,v]
    else:
        # Leading normalized core modes trace the motion and PSF shape.
        Z=np.c_[Q*.35,T]
        m0=np.median(Z,0)
        clip=np.clip(Z-m0,-.5,.5)
        _,h=np.linalg.eigh(clip.T@clip)
        w=clip@h[:,::-1]
        nmode=dict(loose=2,focus=6,rich=10,null6=6,null10=10,shield=6,indep=6,deep=8,partial=7).get(model,4)
        z=w[:,:nmode]
        z=z/np.maximum(.01,mad(z,0))[None,:]**(.68 if model=='deep'else .37)
    v=d['pos']
    return z
def weights(t,Z,model):
    k={'wide':190,'near':60,'spline':170}.get(model,115)
    gap=.55 if model!='instant'else .12
    duration=15. if model!='wide'else 55.
    allp=[];allw=[];n=len(t)
    for i in range(0,n,128):
        sl=slice(i,i+128)
        dt=np.abs(t[sl,None]-t[None,:])
        dist=np.sum((Z[sl,None]-Z[None,:])**2,axis=2)
        if model!='wide':dist+=.000001*(dt/duration)**2
        dist[dt<gap]=1.e10
        j=np.argpartition(dist,k,axis=1)[:,:k]
        D=Z[j]-Z[sl,None]
        m=D.shape[-1]
        # Local linear fit with full quadratic terms of motion and
        # a weak ridge on the secondary coordinates.
        H=np.std(D,axis=1,keepdims=True)
        X=D/np.maximum(H,1.e-5)
        loc=np.take_along_axis(dist,j,1)
        dt=np.take_along_axis(dt,j,1)
        v=np.exp(-2.8*loc/np.maximum(loc.max(1)[:,None],1.e-10))/(1.+(dt/duration)**2)
        a=np.stack([X[:,:,r]*X[:,:,c]for r,c in combinations_with_replacement(range(min(m,3)),2)],2)
        A=np.concatenate([np.ones_like(X[:,:,:1]),X,a],axis=2)
        AT=A.transpose(0,2,1)*v[:,None,:]
        pen=np.r_[0.,np.full(m,.015),np.full(a.shape[-1],.4)]
        B=np.linalg.inv(AT@A+np.diag(pen)[None])[:,0,:]
        w=(B[:,None,:]@AT)[:,0,:]
        # Resist extrapolation for unusually placed cadences.
        big=np.sum(w*w,axis=1)>.7
        w[big]=v[big]/v[big].sum(1)[:,None]
        allp.append(j);allw.append(w)
    j=np.concatenate(allp);w=np.concatenate(allw)
    assert max(abs(w.sum(1)-1.))<1.e-4
    A=csr_matrix((w.ravel(),j.ravel(),np.arange(n+1)*k),shape=(n,n))
    assert np.all(A.diagonal()==0.)
    return A,1./np.sum(w*w,axis=1)
class Visit:
    def __init__(self,mode='core',inject=None):
        self.mode=mode
        ref=mode if mode in ('centre','blur')else 'tri'
        d=data();keep=np.ones(len(d['t']),bool)if mode=='extended'else d['good']
        self.mask=keep
        n=len(keep)
        self.d=d={k:(r[keep]if r.shape[0]==n else r)for k,r in d.items()}
        with np.load(TEMP/f'pos_{ref}.npz')as q:
            self.q=q={k:q[k][keep]for k in ['c','PA','PB','cost','H']}
        if inject is not None:d['F']=d['F']+inject
        self.J=keep
        self.raw,self.total,self.ap,self.sky=fitfield(d)
        self.t=t=d['t'];self.days=t-t.mean()
        assert np.min(np.diff(t))>0.
        self.coords=features(q,self.raw,d,mode)
        self.W,self.neff=weights(t,self.coords,mode)
        self.Us=self.raw/self.total[:,None]
        self.pbar=self.W@self.Us
        self.r0=self.raw-self.total[:,None]*self.pbar
        self.PrB=q['PB'];self.PrA=q['PA']
        self.modelA=self.Us-.004*self.PrB
    def operator(self,model):
        p=self.pbar;h=self.q['H']
        n=len(p);x=self.d['x'];y=self.d['y']
        # Project out low spatial frequencies on the difference image,
        # including uncertainties in the stellar PSF and its derivatives.
        plane=np.stack((np.ones_like(x),x-5.,y-5.),axis=1)
        col=[np.broadcast_to(plane,(n,len(x),3)),p[:,:,None]]
        if model!='simple':col.append(h/1.e5)
        if model=='wing':
            d=self.d['delta'];r=self.q['c'][:,2:4]
            g=(x-r[:,0,None])**2+(y-r[:,1,None])**2
            col.append((g*p)[:,:,None])
        N=np.concatenate(col,2)
        B=self.PrB
        S=self.d['sd']
        rule=dict(psf=.005,core=.002,wing=.002,simple=.002,bright=.0003).get(model,.002)
        err=np.hypot(np.maximum(S,1.),np.hypot(2.,np.maximum(abs(self.raw),10.)*rule))
        A=np.concatenate([B[:,:,None],N],axis=2)/err[:,:,None]
        B0=A.transpose(0,2,1)
        R=(np.linalg.inv(B0@A)@B0)[:,0,:]/err
        assert np.max(abs(np.sum(R*B,axis=1)-1.))<1.e-6
        assert np.max(abs(np.sum(R*p,axis=1)))<1.e-6
        return R,np.sqrt(np.sum((R*S)**2,axis=1))
    def calc(self,z):
        tot=z[:,self.ap].sum(1)
        return z-(self.W@(z/tot[:,None]))*tot[:,None]
    def test(self,Q,F):
        return np.einsum('ij,ij->i',Q,F)
    def linear(self,R,F,dz):
        # Derivative of normalization and prediction with the active
        # references held fixed. Compare to complete refits separately.
        a=(F[:,self.ap].sum(1)*dz)[:,None]
        delta=F*dz[:,None]-self.Us*a
        y=F*dz[:,None]-self.pbar*a-self.total[:,None]*(self.W@(delta/self.total[:,None]))
        return self.test(R,y)
def stats(label,t,x,keep,per=12.2019):
    v=x[keep];a=t[keep];m=np.median(v);s=mad(v)
    z=np.clip(v,m-5.*s,m+5.*s)
    f=np.linspace(1./22.,10.,int(np.ceil(10.*np.ptp(a)*10)))
    w=LombScargle(a,z).power(f,method='fast')
    on=f<1.;j=np.argmax(w);u=np.argmax(np.where(on,w,-1.))
    M=np.c_[np.ones(len(a)),np.cos(2*np.pi*a/per),np.sin(2*np.pi*a/per)]
    b=np.linalg.lstsq(M,z,rcond=None)[0]
    return dict(curve=label,n=len(v),med=m,scatter=s,diff=mad(np.diff(v))/np.sqrt(2.),pmax=1./f[j],power=w[j],
                pslow=1./f[u],slow=w[u],amplitude=np.hypot(*b[-2:]),c=b[1],s=b[2],p12=LombScargle(a,z).power(1./per))
def main(mode):
    S=Visit(mode)
    out=[];q=S.q
    good=(S.neff>2.)&(q['cost']<4.)&(S.total>8.e4)&(S.total<1.8e5)
    t=S.t
    for label,v in [('total',S.total),('sapB',S.d['F'][:,S.d['mB']].sum(1)),('fitB',q['c'][:,1]),('roll',q['c'][:,3])]:
        out.append(stats(label,t,v,good))
    tmap=dict(t=t,cad=S.d['cad'],total=S.total,q=good,neff=S.neff,sky=S.sky[:,0],pos=q['c'][:,2:4])
    rng=np.random.default_rng(29)
    v=rng.normal(size=len(t))
    for model in ('core','wing','simple','bright','psf'):
        R,w=S.operator(model)
        a=S.test(R,S.r0)
        z=S.linear(R,S.PrB,v)
        ds=S.calc(S.raw+.2*S.PrB*v[:,None])-S.r0
        verify=np.max(abs(S.test(R,ds/.2)-z))
        assert verify<1.e-3,verify
        den=v[good]@v[good]
        x=stats(model,t,a,good)
        x.update(phot=med(w),responseB=z[good]@v[good]/den,
           responseA=S.linear(R,S.modelA,v)[good]@v[good]/den,
           verify=verify,roll=spearmanr(a[good],q['c'][good,3]).statistic)
        out.append(x)
        tmap.update({model:a,model+'err':w})
        print(mode,model,int(good.sum()),*[round(x[k],5)for k in ['scatter','diff','pmax','power','pslow','amplitude','responseB','responseA','roll']],flush=True)
    for m in out:m.update(mode=mode)
    save(SP/f'diff_{mode}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
    np.savez_compressed(TEMP/f'curve_{mode}.npz',**tmap)
if __name__=='__main__':main(sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
