"""Look for variable line profiles independent of the static spectrum.

Deduct an arbitrary common spectrum in the unshifted, barycentric frame.
Use every common pixel, measured visit noise and the same spectral noise
model as the full likelihood. Tabulate the response to motion alone for
new block resamples and sky-consistent synthetic injections. Separately
check out-of-sample predictive likelihood of the full spectra.
"""
from blend_model import *
from blend_library import pieces,template,W,spline_filter
from scipy.linalg import qr
from itertools import product
from scipy.special import ndtr
# +w points along increasing eta in the local plane. Holl et al. 2023
# gives Delta RV = -0.146 Delta eta (km/s for mas, true minus assumed).
# The keys below preserve the original trial labels. For DR4, fits
# in rv_response.py and rv_reference.py support a POSITIVE coefficient
# on the measured AL residual for uncorrected spectra. In the old
# files "wrong" and "reverse" denote the positive coefficient,
# "physical" and "geometry" the negative one. Report explicit signs.
AL=-.146
MODELS=[('null',0,0),('rv1',0,1),('rv2',0,-1),('geom',1,0),('edge',-1,0),
        ('orbit1',1,1),('orbit2',1,-1),('reverse1',-1,1),('reverse2',-1,-1)]
GROUPS=dict(null=[0],motion=[1,2],geometry=[3],reverse=[4],physical=[5,6],wrong=[7,8])
def configs(key):
    return ([6,1,9,3,5,7] if key=='w33'else [2,0,1,3,6,7])
def medoid(key,lib,form='common',rep=1,N=2048):
    d=base(key,form,rep,N)
    g=Geometry(lib).setup(d.a,d.d,d.d['cal'],d.p)
    X=np.c_[AL*g.a1,AL*g.a2,g.rv*g.f,g.rv*(1.-g.f)]
    a=np.exp(d.ln-logsumexp(d.ln))
    man=a@X;diam=np.sqrt(np.mean((X-man)**2,axis=1))
    i=np.argmin(np.where(a>.1*a.max(),diam,np.inf))
    dev=np.sqrt(a@(diam**2))
    return g,i,dict(outer=form,bank=N,rep=rep,orbit=i,rms=diam[i],spread=dev,total=d.m[i],fraction=g.f[i,0])
def profiles(g,i):
    x=[];h=[]
    for name,k,j in MODELS:
        u,v=g.predict('cat',j,k*AL/SL)
        x.append(u[i]);h.append(v[i])
    return np.stack(x),np.stack(h)
def fractions(key):return np.array(std(key))
def logavg(x,axis=0):return logsumexp(x,axis=axis)-np.log(x.shape[axis])
def collapse(ll):
    # Integ over velocities, fractions and nodes with equal weights.
    d={}
    for label,I in GROUPS.items():d[label]=logavg(ll[I].reshape((-1,)+ll.shape[3:]))
    return d
def folds(lib):
    t=lib.t
    a=t-t[0]
    groups={'pair':np.unique(np.floor((t+.3)/2.),return_inverse=True)[1].ravel()%2,
            'years':np.floor(a/365.25).astype(int)%2,'split':(t>np.median(t)).astype(int),
            'quarter':np.unique(np.floor((t+1.)/24.),return_inverse=True)[1].ravel()%4,
            'visit':np.arange(len(t))}
    return groups
def full(lib,R,Q,vel,f):
    d,e=R.shape;n=len(vel)
    scores=[];check=0.
    for j in range(d):
        u=R[j]+vel[:,None];v=Q[j]+vel[:,None]
        a,b=lib.join(lib.components(np.arange(e),u,v)[:,None],f[:,None,None])
        if j==0:
            assert np.max(abs(np.diff(u[:,0])-np.diff(vel)))<1.e-8
        scores.append((a,b))
    A,B=np.stack(scores).transpose(1,0,2,3,4)
    sa=A.sum(-1);sb=B.sum(-1);w=margin(sa,sb)
    L=collapse(w)
    out=[];cv=[];individual=[]
    for label,I in GROUPS.items():
        ln=L[label]
        val=w[I]
        p=np.exp(val-logsumexp(val))
        g=p.sum((0,1));r=p.sum((0,2))
        v=dict(model=label,log=ln,gain=ln-L['null'],f=r@f,mode=f[r.argmax()],vpeak=vel[g.argmax()],
               bound=g@(abs(vel)>82.),node=p[0].sum(),height=val.max())
        qstats(v,'v',vel,g);out.append(v)
    for label,x in folds(lib).items():
        for k in sorted(set(x)):
            use=x==k
            h=A[...,use].sum(-1);t=B[...,use].sum(-1)
            m=collapse(margin(sa-h,sb-t))
            for name in L:
                pred=L[name]-m[name]
                delta=pred-(L['null']-m['null'])
                r=dict(block=label,k=k,model=name,n=use.sum(),tmin=lib.t[use].min(),tmax=lib.t[use].max(),
                   train=m[name]-m['null'],observed=pred,diff=delta,complement=m[name])
                if label=='visit':
                    r.update(tid=lib.rows[k]['tid'],sn=lib.rows[k]['snr'],sigma=lib.scale[k],pair1=R[3,k],pair2=Q[3,k])
                    individual.append(r)
                else:cv.append(r)
    return out,cv,individual
def ortho(lib,idx,method):
    Z=[np.ones(lib.n)]
    if method in ('seasons','time'):
        Z.extend([lib.t-np.mean(lib.t),np.sin(lib.t*(2*np.pi/365.25)),np.cos(lib.t*(2*np.pi/365.25))])
    if method=='seasons':
        years=np.floor((lib.t-125.)/365.25)
        for y in sorted(set(years))[1:]:Z.append((years==y).astype(float))
    if method=='calibration':
        for k in ['bary','grvs','correction']:
            z=np.array([float(r[k]or 'nan')for r in lib.rows])
            Z.append(np.where(np.isfinite(z),z-np.nanmean(z),0.))
        Z.append(np.log(lib.scale))
    A=np.stack(Z,axis=1)/lib.scale[:,None]
    q,r,p=qr(A/np.maximum(np.linalg.norm(A,axis=0),1.e-9),mode='economic',pivoting=True)
    q=q[:,abs(np.diag(r))>1.e-7]
    return q
class Contrast:
    def __init__(self,lib,method):
        self.lib=lib;self.method=method
        ix=lib.m.all(0)&pieces(lib.mask)[0]
        self.ix=ix
        self.n=ix.sum();self.maxlost=np.max((lib.m&pieces(lib.mask)[0]).sum(1))-self.n
        assert self.n>15
        r=np.r_[0.,lib.rho*(np.diff(np.flatnonzero(ix))==1)]
        def white(z):return (z[...,ix]-r*np.roll(z[...,ix],1,axis=-1))/np.sqrt(1.-r*r)
        H=np.polynomial.legendre.legvander((W-858.)/12.,2 if lib.mask.startswith('ca')or lib.mask in ('red','mid','blue')else 4).T
        q=np.linalg.qr(white(H).T)[0]
        def term(z):
            u=white(z)
            return u-(u@q)@q.T
        self.term=term
        self.Y=term(lib.y)/lib.scale[:,None]
        self.Q=ortho(lib,ix,method)
        self.P=np.eye(lib.n)-self.Q@self.Q.T
        self.pixels=self.P@self.Y
        self.hat=1.-np.diag(self.P)
        self.C=[spline_filter_columns(term(template(k,h,lib.V)))for k,h in zip(lib.refs,lib.h)]
        self.error=0.
    def model(self,d,side):
        x=(d-self.lib.V[0])/self.lib.step
        assert x.min()>1. and x.max()<self.lib.Q-2
        i=np.floor(x).astype(int);z=(x-i)[...,None]
        C=self.C[side]
        a=(C[i-1]*(1.-z)**3+C[i]*(4.-6.*z*z+3.*z**3)+C[i+1]*(1.+3.*z+3.*z*z-3.*z**3)+C[i+2]*z**3)/6.
        return (self.P@(a/self.lib.scale[:,None]))
    def test(self):
        pred=self.lib
        for i in range(2):
            d=np.linspace(-83.,83.,pred.n)+np.sin(pred.t)
            u=self.model(d,i)
            x=self.term(template(pred.refs[i],pred.h[i],d))/pred.scale[:,None]
            self.error=max(self.error,np.max(abs(self.P@x-u)))
        assert self.error<.0003,self.error
    def coefficients(self,R,Q,vel,f):
        # Visit contributions for a block multiplier, the exact norm,
        # and transfer to a signal inserted in every member of each
        # velocity hypothesis. Zero motion has no variable component.
        n=self.lib.n
        x0=R.shape[0];V=len(vel)
        d=np.zeros((x0,len(f),V,n));c=np.zeros((x0,len(f),V))
        h=np.zeros((x0,len(f),V,x0));j0=0
        fixed=-4.
        mid=len(f)//2
        M=(1.-f[mid])*self.model(R+fixed,0)+f[mid]*self.model(Q+fixed,1)
        K=M.reshape(x0,-1)
        inject=K@K.T
        for j in range(1,x0):
            for start in range(0,V,24):
                ix=slice(start,start+24)
                v=vel[ix,None]
                U=self.model(v+R[j],0)
                Z=self.model(v+Q[j],1)
                a,b=[np.sum(z*self.pixels,axis=2)for z in (U,Z)]
                e,g,r=[np.sum(x,axis=(1,2))for x in (U*U,Z*Z,U*Z)]
                s,t=[z.reshape(len(v),-1)@K.T for z in (U,Z)]
                d[j,:,ix]=(1.-f[:,None,None])*a+f[:,None,None]*b
                c[j,:,ix]=(1.-f[:,None])**2*e+f[:,None]**2*g+2.*f[:,None]*(1.-f[:,None])*r
                h[j,:,ix]=(1.-f[:,None,None])*s+f[:,None,None]*t
        assert min(c.ravel())>=-1.e-7 and np.min(np.diag(inject))>-1.e-7
        ix=np.argmin(abs(vel-fixed))
        if abs(vel[ix]-fixed)<1.e-8:
            self.error0=max(np.max(abs(c[:,mid,ix]-np.diag(inject))),np.max(abs(h[:,mid,ix]-inject)))
            assert self.error0<1.e-6
        else:self.error0=0.
        return d,c,h,inject
def spline_filter_columns(x):
    from scipy.ndimage import spline_filter1d
    return spline_filter1d(x,axis=0,order=3)
def table(C,R,Q,vel,f):
    C.test()
    a,b,h,iq=C.coefficients(R,Q,vel,f)
    L=margin(a.sum(-1),b)
    d=collapse(L)
    g=[]
    for k,use in GROUPS.items():
        z=L[use];p=np.exp(z-logsumexp(z))
        g.append(dict(model=k,log=d[k],flux=p.sum((0,2))@f,node=p[0].sum(),best=z.max(),median=vel[np.searchsorted(p.sum((0,1)).cumsum(),.5)],
            transfer=np.mean(np.diag(iq)[use]),transfer_min=np.min(np.diag(iq)[use]),max_info=b[use].max()))
    return g,a,b,h,iq
def run(tag,key,mask,method,vis,num,step):
    start=monotonic()
    pi=grid(key)[num]
    lib=Library(key,pi,mask,'main',vis,step=1.)
    lib.test(N=42)
    geo,i,label=medoid(key,lib)
    u,v=profiles(geo,i)
    f=fractions(key)
    vel=np.arange(-96.,96.001,step)
    out=F/tag;out.mkdir(exist_ok=True)
    name=f'{key}_{mask}_{method}_{vis}_{num}'
    tab={}
    if method=='base':tab['full'],tab['fold'],tab['visit']=full(lib,u,v,vel,f)
    C=Contrast(lib,method)
    tab['delta'],a,b,h,iq=table(C,u,v,vel,f)
    lab=dict(**lib.table(),**label,method=method,num=num,stepRV=step,bins=len(vel),common=C.n,missing=C.maxlost,lin=C.Q.shape[1],
        hat=C.hat.max(),err=C.error,inject_check=C.error0)
    for kind,t in tab.items():save(out/f'{kind}_{name}.csv',[dict(lab,**r)for r in t])
    np.savez_compressed(out/f'profile_{name}.npz',t=lib.t,f=f,v=vel,d=a,norm=b,inject=h,gram=iq,hat=C.hat)
    print(lab,flush=True)
    print(name,round(monotonic()-start,2),[round(r['log'],3)for r in tab['delta']],flush=True)
if __name__=='__main__':
    tag,keys,masks,methods,vis,ids,step=sys.argv[1:8]
    cases=list(product(keys.split(','),masks.split(','),methods.split(','),vis.split(','),map(int,ids.split(','))))
    k,m,r,o,i=cases[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    run(tag,k,m,r,o,configs(k)[i],float(step))
