"""Use the seven CRIRES+ velocity pairs ONCE. Do not count a published-fit orbit as positions.
Marginalize a separate, unrestricted relative velocity at each epoch. The
linear transformation [v_Ba,v_Bb] -> [(1-f)v_Ba+f*v_Bb,v_Bb-v_Ba] has unit
determinant for f=M_Bb/(M_Ba+M_Bb). Integrate a single shared velocity offset.
Test separate assumptions about a shared calibration shift, component error
correlation and independent jitter. Optional inner mass consistency is kept
strictly separate because it uses the same seven spectra.
"""
from additional import *
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
K='42581'
def readpair():
    rows=list(csv.DictReader(open(D/'inputs'/'gl229_double.csv')))
    assert len(rows)==7
    return np.array([[float(row[k]) for row in rows] for k in ['mjd','Ba','Bb','eBa','eBb']])
def grid(n,a,b):
    p,w=leggauss(n);return .5*((b-a)*p+b+a),.5*w
def setup(nq=56,nj=20,rho=0.,shared=0.,jitter=None,flim=(.30,.60)):
    t,a,b,sa,sb=readpair()
    f,w=grid(nq,*flim)
    if jitter is None:
        jit,u=grid(nj,np.log(30.),np.log(1000.));jit=np.exp(jit)
    else:jit=np.array([jitter]);u=np.ones(1)
    r=np.outer(w,u).ravel()
    F=np.repeat(f,len(jit));J=np.tile(jit,len(f))
    f=F[:,None];j=J[:,None]
    y=(1.-f)*a+f*b
    var=(1.-f)**2*(sa*sa+j*j)+f*f*(sb*sb+j*j)+2*f*(1.-f)*rho*sa*sb+shared**2
    W=1./var
    P=W[:,:,None]*np.eye(len(t))-W[:,:,None]*W[:,None,:]/W.sum(1)[:,None,None]
    assert np.max(abs(P.sum(2)))<1.e-12 and abs(sum(r)-1.)<1.e-12
    z=np.einsum('nij,nj->ni',P,y)
    null=(z*y).sum(1)
    c=np.log(r)-.5*(np.log(var).sum(1)+np.log(W.sum(1))+null)
    return t,F,J,P,z,c,y,var,null
def likelihood(v,p):
    t,f,j,Q,s,c,*_=p
    X=np.asarray(v)
    # Project every orbit against the nuisance grid exactly.
    mat=X[:,None,:]*X[:,:,None]
    return c+X@s.T-.5*(mat.reshape(len(X),-1)@Q.reshape(len(Q),-1).T)
def check(p):
    t,F,J,Q,s,c,y,var,null=p
    v=250.*np.sin(.33*t)
    L=likelihood(np.array([v,v+25100.,np.zeros_like(v)]),p)
    err=max(abs(L[0]-L[1]))
    assert err<1.e-8 and max(abs(L[2]-c))<1.e-12
    for i in range(0,len(F),7):
        u=y[i]-v;w=1./var[i];chi=np.sum(w*(u-np.average(u,weights=w))**2)
        assert abs(chi-null[i]+2.*(L[0,i]-c[i]))<1.e-8
    return err
modes={'variable':{},'reported':dict(jitter=0.),'independent323':dict(jitter=323.),
       'shared_100':dict(shared=100.),'shared_300':dict(shared=300.),
       'positive_cov':dict(rho=.5),'negative_cov':dict(rho=-.5),'ordered':dict(flim=(.30,.50))}
def update(j,rep,n=24576):
    m=Model(K);h=HOSTS[j];seed=992016+17*j+rep;rng=np.random.default_rng(seed)
    path,info=list(list_results(K,j,['added']))[rep]
    with np.load(path) as a:
        v=probability(a['lw']);u=resamp(v,n,rng);x=a['x'][u];meta=a['meta'][u]
    t=readpair()[0]
    v=np.vstack([predict(m,x[i:i+1024],h,t)[2][:,:,2] for i in range(0,n,1024)])
    v-=v.mean(axis=1,keepdims=True)
    mb=meta[:,5];plx=meta[:,7]
    f=np.zeros(n) if 'B' not in h else np.exp(x[:,m.nw+7*h.index('B')+1])
    mass=mb*f;inner=mb-mass
    q=dict(hd=K,j=j,rep=rep,seed=seed,source=info['seed'],trials=n,original=info['logz'])
    rows=[]
    def collect(name,logl,**kw):
        w=probability(logl);gain=logsumexp(logl)-np.log(n)
        row=dict(q,variant=name,ln_gain=gain,updated=info['logz']+gain,ess=ess(w),largest=max(w),
            se=np.std([logsumexp(a)-np.log(len(a)) for a in np.array_split(logl,12)],ddof=1)/np.sqrt(12.),**kw)
        for a,y in [('mass',mass),('inner',inner),('total',mb),('rvrange',np.ptp(v,axis=1))]:
            for prob,val in zip(['16','50','84','95'],quant(y,w,[.16,.50,.84,.95])):row[a+prob]=val
        if 'B' in h:
            d=orbit_values(x,meta,h,m.nw,h.index('B'))
            for key in ['K','p','e']:
                for prob,val in zip(['16','50','84','95'],quant(d[key],w,[.16,.50,.84,.95])):row[key+prob]=val
            row.update(p_mass1=w@(mass>1.),p_mass2=w@(mass>2.))
        rows.append(row)
        return w
    collect('original',np.zeros(n))
    for name,kw in modes.items():
        p=setup(**kw);err=check(p);nuis=np.full(len(p[1]),-np.inf);res=[]
        for i in range(0,n,384):
            mtx=likelihood(v[i:i+384],p)
            nuis=np.logaddexp(nuis,logsumexp(mtx,axis=0))
            res.append(logsumexp(mtx,axis=1))
        c=np.concatenate(res)
        assert abs(logsumexp(c)-logsumexp(nuis))<1.e-8
        lnull=logsumexp(p[5])
        w=probability(nuis);extra={}
        for key,b in [('fraction',p[1]),('jitter',p[2])]:
            for label,value in zip(('16','50','84'),quant(b,w,[.16,.5,.84])):extra[key+label]=value
        collect(name,c-lnull,offset_error=err,**extra)
        if name=='variable':
            test=setup(nq=96,nj=32)
            bias=np.max(abs(logsumexp(likelihood(v[:48],test),axis=1)-logsumexp(test[5])-c[:48]+lnull))
            rows[-1]['quad_change']=bias
            assert bias<.003,bias
    # Sensitivity only. The inner orbit mass estimate with a uniform total
    # mass prior is 70.0 +0.9/-0.8, with parallax 173.574 mas. Recast the
    # angular mass approximation at each wide-orbit parallax. No combined
    # double-lined + inner-mass product is used.
    residual=inner*(plx/173.574)**3-70.
    for width in [.85,1.70]:
        collect('inner_mass_'+str(width),-.5*(residual/width)**2)
    write('double_%02d'%(rep*5+j),rows)
    print(j,rep,rows[1],flush=True)
def summarize():
    rows=sum([read('double_%02d'%i) for i in range(15)],[]);out=[]
    for label in modes.keys()|{'inner_mass_0.85','inner_mass_1.7','original'}:
        vals=[]
        for j in range(5):
            r=[v for v in rows if v['variant']==label and int(v['j'])==j];assert len(r)==3
            vals.append([float(a['updated']) for a in r])
        vals=np.array(vals)
        for rep in [-1,0,1,2]:
            z=logsumexp(vals,axis=1)-np.log(3.) if rep<0 else vals[:,rep]
            out.append(dict(variant=label,rep=rep,M0=z[0],M1=z[1],M2=z[2],M3=z[3],M4=z[4],
                   lnB0=z[2]-z[0],lnAB_A=z[3]-z[1],lnAB_AA=z[3]-z[4],lnA0=z[1]-z[0],
                   lnMix=np.logaddexp(z[2],z[3])-np.logaddexp(z[0],z[1])))
    base={r['rep']:r for r in out if r['variant']=='original'}
    for r in out:
        for s in ['lnB0','lnAB_A','lnMix']:r['change_'+s]=r[s]-base[r['rep']][s]
    write('double_summary',sorted(out,key=lambda r:(r['variant'],r['rep'])))
def fixed(which,N=128,nmass=285):
    # A conditional, circular, uniform projected-mass prior out to 10%
    # of an adopted 71 MJ total. Broad priors or long periods are uninformative.
    label=list(modes)[which]
    p=setup(**modes[label]);err=check(p)
    t,f,j,Q,s,c,y,var,chis=p
    checks=[];curves=[];records=[]
    f0,j0=[quant(u,probability(c),.5) for u in (f,j)]
    _,va,vb,sa,sb=readpair()
    yy=va*(1.-f0)+vb*f0
    m=modes[label];noise=np.sqrt((1.-f0)**2*(sa**2+j0**2)+f0**2*(sb**2+j0**2)+2.*f0*(1.-f0)*m.get('rho',0.)*sa*sb+m.get('shared',0.)**2)
    off=np.average(yy,weights=1./noise**2)
    for i,ti in enumerate(t):
        records.append(dict(model=label,mjd=ti,f=f0,jitter=j0,ba=va[i],bb=vb[i],centre=yy[i],error=noise[i],
                           residual=yy[i]-off,gamma=off,chi2=sum(((yy-off)/noise)**2)))
    phases=np.arange(N)*2*np.pi/N
    grid=np.linspace(0.,7.1,nmass);w=np.ones(nmass);w[[0,-1]]=.5
    for P in [75.,100.,150.,171.46,277.59,500.,800.,1000.]:
        axis=((71./MJ)*(P/YR)**2)**(1./3.)
        unit=2.*np.pi*axis*AU/(86400.*P*71.)
        F=unit*np.sin(2.*np.pi/P*(t-t.mean())+phases[:,None])
        a=F@s.T;b=np.einsum('ij,kjl,il->ik',F,Q,F,optimize=True)
        L=[]
        for masses in np.array_split(grid,19):
            x=masses[:,None,None]
            y=c+x*a-.5*x**2*b
            L.extend(logsumexp(y,axis=(1,2))-np.log(N)-logsumexp(c))
        L=np.asarray(L)
        assert abs(L[0])<1.e-6
        z=logsumexp(L,b=w)-np.log(w.sum())
        qw=probability(L+np.log(w));q=dict(model=label,period=P,n_phase=N,n_mass=nmass,k1=unit,
            ln_average=z,ln_1=np.interp(1.,grid,L),ln_2=np.interp(2.,grid,L),m50=quant(grid,qw,.5),
            m95=quant(grid,qw,.95),prior95=.95*7.1,offset_check=err)
        checks.append(q)
        for x,r in zip(grid,L):curves.append(dict(model=label,period=P,mass=x,ln_ratio=r))
    write('centre_%d'%which,records);write('circumbinary_%d'%which,checks);write('rvgrid_%d'%which,curves)
    print(label,checks[1])
if __name__=='__main__':
    if sys.argv[1]=='grid':fixed(*map(int,sys.argv[2:]))
    elif sys.argv[1]=='summary':summarize()
    else:
        rep,j=divmod(int(sys.argv[1]),5);update(j,rep,*map(int,sys.argv[2:]))
