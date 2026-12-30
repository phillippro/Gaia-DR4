"""Compare the dimming of TIC 20375215 with detector response at the
positions of the star, the wide companion and two closer field sources.
All separations tangent plane east/north from Gaia source A, arcsec.
"""
from tri_image import *
from scipy.ndimage import map_coordinates, spline_filter
from scipy.linalg import solve_triangular
from scipy.special import log_ndtr
from scipy.optimize import least_squares
OUT=F/'located'
Y,X=np.indices((11,11)).reshape(2,121)
EYE=np.eye(121)
DIFFS=np.array([[-1,0],[0,1],[1,0],[0,-1]])
PLANE=np.c_[np.ones_like(X),X-5,Y-5]
def mix(p,xy,scale=9.,o=58.,prefilt=False):
    # Pixel-center convention of CRPIX1P=CRPIX2P=59 (one-based).
    x,y=np.atleast_2d(xy).T
    pt=np.array([o+scale*(Y-y[:,None]),o+scale*(X-x[:,None])])
    return map_coordinates(p,pt,order=3,mode='constant',prefilter=prefilt,cval=0.)
def anchor(s,v):
    with np.load(F/'prfs.npz')as d:p=spline_filter(d[str(s)],order=3)
    # External position from the sky projection. A common pointing/response
    # shift is learned from the out-of-event median. Include faint C and D.
    xy=v['sky']
    a=v['star']/v['F0']
    sigma=np.maximum(.00012, np.maximum(a,0.)*.03+.00008)
    def unpack(z):
        model=mix(p,xy+z[:2]);weights=np.array([z[2],.0001,.0026,.0009])
        return weights@model+PLANE@z[3:]
    def fun(z):
        return (unpack(z)-a)/sigma
    z=least_squares(fun,[0,0,1.05,0,0,0],method='trf',loss='soft_l1',
        bounds=([-.65,-.65,.75,-.005,-.002,-.002],[.65,.65,1.45,.005,.002,.002])).x
    fitted=unpack(z)
    origin=xy[0]+z[:2]
    err=np.linalg.norm(a-fitted)/np.linalg.norm(a)
    frac=mix(p,origin)[0,v['mask']].sum()
    observed=(a-PLANE@z[3:])/z[2]
    def response(theta,kind):
        t=origin+theta
        if kind=='field':
            return mix(p,t)
        if kind=='native':
            return mix(p,t-z[:2])
        if kind=='star':
            return mix(observed.reshape((11,11)),theta,scale=1.,o=0.,prefilt=True)
        if kind=='anchored':
            # Relative response of a translated source at the actual detector
            # phase. Apply the small measured residual near the central star.
            d0=observed-mix(p,origin)[0]
            return mix(p,t)+mix(d0.reshape(11,11),theta,scale=1.,o=0.,prefilt=True)
        raise ValueError(kind)
    return response,dict(seg=s,dx=z[0],dy=z[1],amp=z[2],frac=frac,err=err,bg=z[3],x=xy[0,0],y=xy[0,1])
def sector(s,tag,code,opt,points,rs):
    with np.load(S0/'slices'/f'{s}_{tag}_{code}.npz')as f:v={k:f[k]for k in f.files}
    fun,a=anchor(s,v)
    sky=v['sky']
    dirs=(sky-sky[:1])@(v['m'].T*3600.)
    # Multiplicative covariance rescaling from the distribution of
    # shifted-ephemeris aperture sums. A floor prevents deflation.
    shrink={'diag':1.,'mild':.1,'half':.5,'robust':.6}.get(opt,.25)
    C=v['cov']
    if opt=='robust':C=(C+v['empirical'])*.5
    M=v['mask']
    sig0=np.sqrt(C[M][:,M].sum())
    sig=np.std(v['null'][:,M].sum(1))
    sc=1. if opt=='fixed'else max(1.,sig/sig0)
    C=((1.-shrink)*C+shrink*np.diag(C.diagonal()))*sc**2
    cov=np.linalg.cholesky(C)
    w=solve_triangular(cov,EYE,lower=True)
    r0=sky[0]
    nuis=PLANE.copy()
    if opt=='none':nuis=PLANE[:,:0]
    if opt in ('motion','deriv'):
        g=fun(.003*DIFFS,'field')
        nuis=np.column_stack([PLANE,g[0]-g[2],g[1]-g[3]])
        if opt=='deriv':
            # Fit a free time-variable flux on A as well: use only
            # higher spatial orders (not defined for the A template).
            raise ValueError(opt)
    Q=np.linalg.qr(w@nuis)[0];W=w-Q@(Q.T@w)
    assert np.linalg.norm(W@nuis)<1.e-7
    form='anchored'if opt not in ['star','field','native']else opt
    # Normalize to nominal integrated flux of A, independent of
    # aperture throughput at the test location. 1 ppm of A = 1 unit.
    f0=v['F0']*(1./a['frac'])
    xf=np.linalg.inv(v['m'].T*3600.)
    def maps(pt):
        u=fun(np.asarray(pt)@xf,form)*f0*1.e-6
        return u@W.T
    locations=np.row_stack([dirs,points])
    t=maps(locations);k=np.sum(t*t,1)
    w0=v['w'];y0=v['y'];m0=v['observed'];null=v['null'];h0=W@m0
    obs=t@h0
    other=null@W.T@t[:4].T
    if s==9:assert np.linalg.norm(dirs[1]-[42.,-28.])<2.,dirs
    n0=other.std(0)/np.sqrt(k[:4])
    a.update(scale=sc,events=len(w0),count=len(null),score0=obs[0]/np.sqrt(k[0]),
        norm=n0[0],normB=n0[1],normC=n0[2],normD=n0[3])
    # Cross-sector combination of independent off-phase stacks.
    # Store the matched scores for the first four (fixed) sky hypotheses.
    count=8192;idx=rs.integers(len(null),size=count)
    mix0=other[idx]
    v1=(t[:4]@t[:4].T)
    numevt=w0[:,None]*(y0@W.T@t[:4].T)/w0.sum()
    assert np.max(abs(numevt.sum(0)-obs[:4]))<1e-9
    resid=numevt-w0[:,None]*obs[None,:4]/w0.sum()
    eta=rs.choice([-1.,1.],size=(count,len(w0)))
    boot=eta@resid*np.sqrt(len(w0)/(len(w0)-1.))
    # A sample for positional simulations with known injected
    # sources. Scores sampled at the same phase for every pixel.
    bins=224
    stacked=(null[idx[:bins]]@W.T)@t.T
    syn=v1.copy()
    return dict(seg=s,t=t,y=h0,obs=obs,k=k,sim=mix0,boot=boot,bins=stacked,cross=syn,
        wn=w0/w0.sum(),single=numevt,epoch=v['orbit'],a=a,dirs=dirs)
def measure(o,k,w=300.):
    a=k+1./w**2
    z=o/np.sqrt(a)
    return .5*z*z+log_ndtr(z)+np.log(2.)-.5*np.log1p(k*w*w)
def compare(d,mode,info):
    n=sum(x['obs'][:4]for x in d)
    k=sum(x['k'][:4]for x in d)
    sc=n/np.sqrt(k)
    z=measure(n,k)
    sim=sum(x['sim']for x in d)
    boot=sum(x['boot']for x in d)
    cross=sum(x['cross']for x in d)
    assert np.allclose(k,cross.diagonal())
    dep=n/k
    out=[]
    for j,host in enumerate('ABCD'):
        ZZ=sim[:,j]/np.sqrt(k[j])
        inject=sim+max(0.,dep[j])*cross[j]
        bootin=boot+max(0.,dep[j])*cross[j]
        sz=measure(inject,k);bz=measure(bootin,k)
        # Change of best log likelihood when host A is preferred over an
        # injected B/C/D at that object's own best positive flux loss.
        test=sz[:,0]-sz[:,j]
        test2=bz[:,0]-bz[:,j]
        ratioA=cross[0,j]/np.sqrt(k[j]*k[0])
        dst=(z[0]-z[j])
        # Conditional shape-only residual of template A after allowing an
        # arbitrary (even negative) normalization on j.
        if j>0:
            v=cross[j,0]/k[j];f=np.sqrt(k[0]-v*cross[j,0])
            obs=(n[0]-v*n[j])/f
            sam=(sim[:,0]-v*sim[:,j])/f
            emp=(boot[:,0]-v*boot[:,j])/f
            stat=[obs,np.std(sam),np.std(emp),float((1+sum(sam>=obs))/(1+len(sam))),float((1+sum(emp>=obs))/(1+len(emp)))]
        else:stat=[np.nan]*5
        out.append(dict(**info,subset=mode,host=host,loss=dep[j],se=1./np.sqrt(k[j]),snr=sc[j],logZ=z[j],
            rel=dst,rho=ratioA,ctrl=ZZ.std(),ctrlSE=np.std(sim[:,j])/k[j],eventSE=np.std(boot[:,j])/k[j],
            nullp=(1+sum(ZZ>=sc[j]))/(1+len(ZZ)),choose=np.mean(sz.argmax(1)==j),bootchoose=np.mean(bz.argmax(1)==j),
            favorA=(1+sum(test>=dst))/(1+len(test)),bootA=(1+sum(test2>=dst))/(1+len(test2)),
            residual=stat[0],resid_sd=stat[1],event_sd=stat[2],resid_p=stat[3],event_p=stat[4]))
    return out
def locate(tag,code,opt):
    OUT.mkdir(exist_ok=True)
    info=dict(tag=tag,clock=code,opt=opt)
    x=np.arange(-55.,55.01,1.25)
    points=np.array(np.meshgrid(x,x)).reshape(2,-1).T
    rs=np.random.default_rng(7832148)
    d=[sector(s,tag,code,opt,points,rs)for s in SECS]
    lab=f'{tag}_{code}_{opt}';summary=[]
    save(OUT/f'positions_{lab}.csv',[a['a']for a in d])
    for key,ix in [('all',d),('early',d[:3]),('late',d[3:])]+[(str(t['seg']),[t])for t in d]:
        summary.extend(compare(ix,key,info))
    for i,t in enumerate(d):
        summary.extend(compare(d[:i]+d[i+1:],'omit'+str(t['seg']),info))
    # LOO by individual event.
    num=sum(a['obs'][:4]for a in d);den=sum(a['k'][:4]for a in d)
    loo=[]
    for a in d:
        for j,y,w in zip(a['epoch'],a['single'],a['wn']):
            z=measure(num-y,den-a['k'][:4]*w)
            loo.append(dict(seg=a['seg'],j=j,loss=(num-y)[0]/(den[0]-a['k'][0]*w),vsB=z[0]-z[1],vsC=z[0]-z[2],vsD=z[0]-z[3]))
    save(OUT/f'loo_{lab}.csv',loo)
    save(OUT/f'sources_{lab}.csv',summary)
    n=sum(a['obs'] for a in d);k=sum(a['k']for a in d)
    mat=sum(a['bins']for a in d)
    gg=measure(n,k);L=gg[4:].copy()
    pos=points[L.argmax()]
    vv=np.exp(L-L.max());vv/=vv.sum()
    def quant(d0):
        i=np.argsort(d0)
        return np.interp([.16,.5,.84,.95],np.cumsum(vv[i]),d0[i])
    qx=quant(points[:,0]);qy=quant(points[:,1]);qa=quant(np.hypot(*points.T))
    m0=dict(**info,x=pos[0],y=pos[1],x16=qx[0],x50=qx[1],x84=qx[2],y16=qy[0],y50=qy[1],y84=qy[2],
        d50=qa[1],d95=qa[3],boundary=vv[(abs(points)>53.).any(1)].sum())
    for j,key in enumerate('ABCD'):
        cross=sum(a['t']@a['t'][j]for a in d)
        # 160 ppm reference for all injection positions, no aperture truncation.
        test=measure(mat+160.*cross,k)
        pos0=points[test[:,4:].argmax(1)]
        true=next(iter(d))['dirs'][j]
        drift=np.linalg.norm(pos0-true,axis=1)
        ref=test[:,4:].max(1)-test[:,j]
        m0.update({key+'D':L.max()-gg[j],key+'x':true[0],key+'y':true[1],key+'rad68':np.quantile(drift,.68),
            key+'rad95':np.quantile(drift,.95),key+'d95':np.quantile(ref,.95),key+'hit':np.mean(ref>=L.max()-gg[j]),
            key+'pick':np.mean(np.argmax(test[:,:4],1)==j)})
    save(OUT/f'map_{lab}.csv',[m0])
    if opt=='main'and tag=='main':
        np.savez_compressed(OUT/f'grid_{code}.npz',x=x,L=L.reshape(len(x),-1)-L.max(),dirs=np.stack([a['dirs']for a in d]))
    print({k:round(v,3)if isinstance(v,float)else v for k,v in m0.items()})
    print([(a['host'],round(a['loss'],1),round(a['se'],2),round(a['rel'],1))for a in summary[:4]],flush=True)
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    tag,opt=sys.argv[1].split(',')[i//2].split('/')
    locate(tag,[0,65][i%2],opt)
