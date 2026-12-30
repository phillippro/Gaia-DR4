"""Global velocity search on J1351 A's pipeline and pixel reductions.

Each reduction is analysed separately. The score expansion for the
pixel data is checked against the original profile at each leading
period. Use independent frequency trials within each setting and the
same random signs for all templates with the same selected visits.
"""
from rvs_pixel import *
from host_rvs_pixel import CASE
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize
from scipy.linalg import eigh
import zlib
Y=365.25;J=1047.35;T=2.*np.pi;M=620.
def amplitude(p,m=13.):return 4.74047*T*(M/J)**(1./3.)*(p/Y)**(-1./3.)*(m/M)
def clipped(l,U,b,k):
    # Diagonalized normal equations. The multiplier of the radius
    # constraint is positive only for the period-amplitude boundary.
    g=np.einsum('nji,nj->ni',U,b)
    h=g/l
    use=np.sum(h*h,1)>k*k
    if use.any():
        G=g[use];a=l[use];c=k[use]
        low=np.zeros(len(c));high=np.linalg.norm(G,axis=1)/c
        for i in range(37):
            t=.5*(low+high)
            w=np.sum((G/(a+t[:,None]))**2,1)>c*c
            low=np.where(w,t,low);high=np.where(w,high,t)
        h[use]=G/(a+high[:,None])
    gain=(h*(2*g-l*h)).sum(1)
    co=np.einsum('nij,nj->ni',U,h)
    assert np.max(np.linalg.norm(co,axis=1)-k)<2.e-7
    return gain,co
def search(l,U,cap,rhs):
    # rhs has shape (freq, trial, coordinate). The minimum eigenvalue
    # supplies a valid upper bound for all unoptimized frequencies.
    g=np.einsum('fij,fni->fnj',U,rhs)
    free=(g*g/l[:,None,:]).sum(2)
    s=np.linalg.norm(g,axis=2)
    a=np.minimum(s/l[:,:1],cap[:,None])
    ub=np.minimum(free,a*(2.*s-a*l[:,:1]))
    cols=np.arange(len(rhs[0]));ix=np.argmax(ub,axis=0)
    best,coef=clipped(l[ix],U[ix],rhs[ix,cols],cap[ix])
    error=max(0.,max(best-ub[ix,cols]))
    i,j=np.where(ub>best[None]+1.e-8)
    for h in range(0,len(i),8192):
        w=i[h:h+8192];t=j[h:h+8192]
        v=ub[w,t]>best[t]+1.e-8
        if not v.any():continue
        w=w[v];t=t[v]
        y,x=clipped(l[w],U[w],rhs[w,t],cap[w])
        for q in np.unique(t):
            v=np.flatnonzero(t==q)
            f=v[np.argmax(y[v])]
            if y[f]>best[q]:best[q]=y[f];ix[q]=w[f];coef[q]=x[f]
    return best,ix,coef,error
def read_visits(ref,part,weights,vis):
    R=[r for r in rd(F/'w23_epochs.csv')if vis=='all'or r['keep']=='1']
    # The velocity offset and the outer drift are nuisance parameters.
    t=np.array([float(r['tRC'])for r in R])-7.5*Y
    pipe=np.array([float(r['v'])for r in R])
    sig=np.array([float(r['err'])for r in R])
    aux=None;floor=0;offset=0.;width=-1.
    if ref=='pipeline':y=pipe.copy();s=sig.copy()
    else:
        cache=CACHE/f'w23_{ref}_{part}_{weights}_{vis}.npz'
        with np.load(cache)as z:
            assert list(z['id'])==[int(r['tid'])for r in R]
            v=z['v'];L=z['L'];h=z['h']
        i,j=np.unravel_index(np.argmax(L.sum(1)),(len(h),len(v)))
        assert abs(v[j])<30.
        offset=v[j];width=h[i]
        fit=CubicSpline(v,L[i].T)
        slope=fit(offset,1)
        H=-fit(offset,2)
        assert H.sum()>0.
        # Where curvature is negative or tiny the local score is still
        # defined. Bound its inverse variance using the observed spread.
        low=.075*np.median(H[H>0.])
        floor=sum(H<low);w=np.maximum(H,low)
        w*=sum(H)/sum(w)
        y=offset+slope/w;s=1./np.sqrt(w)
        aux=(v,L,i)
    return R,t,y,s,pipe,aux,dict(v0=offset,broad=width,floor=floor)
def nuisance(R,t,label):
    a=[np.ones(len(t))];keep=a[0]>0
    if label!='flat':a.append(t/Y)
    if label in ('angle','field'):
        theta=np.array([float(r['theta'] or 'nan')for r in R])
        keep=np.isfinite(theta)
        for j in [1.,2.,3.]:a.extend([np.cos(j*theta),np.sin(j*theta)])
        a.append(np.array([float(r['fov']or 'nan')for r in R])-1.5)
    if label in ('quality','field'):
        a.append(np.array([float(r['vcor'])for r in R])/30.)
        a.append(np.array([float(r['snr'])for r in R])/10.)
        a.append(np.array([float(r['deblend'])for r in R]))
    if label=='curve':a.append((t/Y)**2)
    z=np.column_stack(a)[keep]
    z=z[:,np.linalg.norm(z,axis=0)>1.e-8]
    assert np.linalg.matrix_rank(z)==z.shape[1]
    return keep,z
def projection(y,X,s,pixel):
    def solve(j):
        w=1./(s*s+j*j);A=X.T*w
        H=A@X;inv=np.linalg.inv(H)
        beta=inv@(A@y);g=w*(y-X@beta)
        ell=.5*(sum(np.log(w))-np.linalg.slogdet(H)[1]-sum(g*g/w))
        return w,beta,ell,inv,g
    z,r=leggauss(54)
    jit=.01*2000.**((z+1.)*.5)
    l=np.array([solve(j)[2]for j in jit])+np.log(.5*r)
    post=np.exp(l-logsumexp(l))
    j=float(np.interp(.5,post.cumsum()-.5*post,jit))
    scale=0. if pixel else j
    w,beta,ell,C,g=solve(scale)
    return scale,w,beta,C,g,j
def rawcheck(y,s,X,keep,aux,base,co,M0):
    if aux is None:return {}
    v,L,i=aux
    x0=base
    x1=np.r_[base,co]
    F0=X;F1=np.c_[X,M0]
    # Refit all linear nuisance velocities directly in the selected
    # spectral peak and at the same orbital phase and amplitude.
    L=L[:,keep,:]
    model=CubicSpline(v,L[i].T)
    def score(z):
        assert np.max(abs(z))<70.
        return np.diag(model(z)).sum()
    def fit(H,x,delta):
        def obj(z):
            m=H@z+delta
            return -score(m),-H.T@np.diag(model(m,1))
        a=minimize(obj,x,jac=True,method='BFGS',options={'gtol':1.e-6})
        return -a.fun,a.x,max(abs(a.jac))
    z0,t0,r0=fit(F0,x0,0.)
    z1,t1,r1=fit(F0,x0,M0@co)
    def exact(t):
        return np.array([np.diag(CubicSpline(v,l.T)(t)).sum()for l in L])
    d=2.*(logsumexp(exact(F0@t1+M0@co))-logsumexp(exact(F0@t0)))
    return dict(raw_fixed=2.*(z1-z0),raw_width=d,gradient=max(r0,r1))
def data_id(ref,part,weights,v):return '_'.join([ref,part,weights,v])
def analyze(core,tag,vis,spec,mode,reps,step,job):
    ref,part,weights=spec
    R,t,y,s,pipe,aux,meta=core
    keep,X=nuisance(R,t,mode)
    t,y,s,pipe=[v[keep]for v in (t,y,s,pipe)]
    j,w,beta,C,g,jest=projection(y,X,s,aux is not None)
    f=np.linspace(1./300.,2.,int(np.ptp(t)*(2.-1./300.)*step)+1)
    # Include the exact two previously noticed frequencies in controls.
    f=np.r_[f,1./1.26085,1./2.022]
    angle=T*f[:,None]*t
    Z=np.stack([np.cos(angle),np.sin(angle)],2)
    A=(Z.transpose(0,2,1)*w)@X
    H=(Z.transpose(0,2,1)*w)@Z-A@C@A.transpose(0,2,1)
    l,U=np.linalg.eigh(H)
    assert min(l[:,0])>1.e-8
    cap=amplitude(1./f)
    true=np.einsum('fij,i->fj',Z,g)
    exact,co=clipped(l,U,true,cap)
    best=int(np.argmax(exact))
    b,i,x,check=search(l,U,cap,true[:,None])
    assert abs(b[0]-exact[best])<1.e-6
    lab=dict(tag=tag,ref=ref,part=part,weight=weights,vis=vis,model=mode,index=job,n=len(t),p=len(beta),
             nfreq=len(f),span=np.ptp(t),chi=sum(g*g/w),jit=j,estimate=jest,check=check,corr=np.corrcoef(y,pipe)[0,1],**meta)
    ranks=[];taken=[]
    loc=np.where((exact>=np.roll(exact,1))&(exact>=np.roll(exact,-1)))[0]
    for u in loc[np.argsort(exact[loc])[::-1]]:
        if any(abs(f[u]-v)<1./np.ptp(t)for v in taken):continue
        taken.append(f[u]);ranks.append(('peak'+str(len(taken)),u))
        if len(taken)>=10:break
    ranks.extend([('at1',len(f)-2),('at2',len(f)-1)])
    peaks=[]
    for name,k in ranks:
        P0=1./f[k];K0=np.linalg.norm(co[k])
        pr=dict(**lab,rank=name,P=P0,power=exact[k],K=K0,min_mass=13.*K0/cap[k],sin=co[k,1],cos=co[k,0])
        if aux is not None and (name in ('peak1','at1','at2')):
            pr.update(rawcheck(y,s,X,keep,aux,beta,co[k],Z[k]))
        peaks.append(pr)
    assert abs(peaks[0]['power']-exact[best])<1.e-6
    # Null calibration uses the complete physical search every time.
    z=Z.transpose(0,2,1)-(A@C)@X.T
    basis=z.reshape(-1,len(t))
    null=[]
    for kind in ['normal','single','d3','d14']:
        seed=zlib.crc32(f'{vis}_{kind}_{len(t)}_{reps}'.encode())
        rng=np.random.default_rng(seed)
        if kind=='normal':v=rng.normal(size=(len(t),reps))*np.sqrt(w[:,None])
        else:
            label=np.arange(len(t)) if kind=='single'else np.unique(np.floor(t/float(kind[1:])),return_inverse=True)[1]
            v=g[:,None]*rng.choice([-1.,1.],size=(max(label)+1,reps))[label]
        allp=[];allf=[];err=0.
        for k in range(0,reps,24):
            h=(basis@v[:,k:k+24]).reshape(len(f),2,-1).transpose(0,2,1)
            h1,i,x,e=search(l,U,cap,h)
            err=max(err,e)
            allp.extend(h1);allf.extend(f[i])
        b=np.array(allp)
        q=np.percentile(b,[50,95,99])
        null.append(dict(**lab,trial=kind,seed=seed,reps=reps,power=exact[best],P=1./f[best],mass=13.*np.linalg.norm(co[best])/cap[best],
                         med=q[0],q95=q[1],q99=q[2],error=err,bigger=sum(b>=exact[best]),tail=(1.+sum(b>=exact[best]))/(reps+1.)))
    print(ref,part,vis,mode,len(t),1./f[best],exact[best],*[r['tail']for r in null],flush=True)
    return peaks,null
def run():
    tag,models,modes,visits,reps,step=sys.argv[1:7]
    jobs=list(itertools.product(map(int,models.split(',')),modes.split(','),visits.split(',')))
    job=int(os.getenv('SLURM_ARRAY_TASK_ID',0));index,mode,vis=jobs[job]
    spec=('pipeline','all','formal')if index==-1 else CASE[index]
    out=F/tag;out.mkdir(exist_ok=True)
    g=read_visits(*spec,vis)
    p,b=analyze(g,tag,vis,spec,mode,int(reps),int(step),index)
    name=data_id(*spec,vis)+'_'+mode+'.csv'
    save(out/('search_'+name),b)
    save(out/('best_'+name),p,list(dict.fromkeys(x for r in p for x in r)))
if __name__=='__main__':run()
