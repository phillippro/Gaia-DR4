"""Integrate the two narrow J1351 velocity bands with separate prior draws.

Each cell uses the full 0.5--300 d prior conditioned only on the stellar
frequency being in the cell, and the same physical filters as host_guided.
No duplication of orbital weight with the original broad-domain result.
"""
from infrared_joint import *
def draw(h,model,u,per,flat):
    # Log-uniform P within the selected frequency range, with a defensive
    # uniform fraction over all coordinates. Sobol dimension 14 selects
    # the mixture. No logarithmic period correction because every draw
    # uses the same conditional period prior.
    lo=1./per-1./1900.;hi=1./per+1./1900.
    x=u[:,:14].copy();v=x[:,7:]
    f=lo*(hi/lo)**v[:,1]
    v[:,1]=np.log(2./f)/L
    i=np.searchsorted(model.bound,f,side='right')-1
    assert min(i)>=0 and max(i)<len(model.phase)
    phi=model.phase[i];s=model.scale[i];g=u[:,14]>=flat
    ph=2.*v[:,6]
    off=s*np.tan(np.pi*(ph%1.-.5))
    v[g,6]=np.mod((phi-v[:,4]+.5+off+.5*np.floor(ph))[g],1.)
    eta=v[:,6]-.5+v[:,4]
    r=np.exp(-2.*T*s)
    qp=(1.-r*r)/(1.+r*r-2.*r*np.cos(2.*T*(eta-phi)))
    v[g,2]=1.-np.sqrt(1.-v[g,2])
    qe=2.*(1.-v[:,2])
    mass=params(h.a,h.A.d,h.A.d['mass'],1)['host']
    trial=model.mass[i]*(mass/620.)**(2./3.)/np.maximum(.04,np.sqrt(1.-(2.*v[:,3]-1.)**2))
    slope=np.log(13.)
    center=np.clip(np.log(np.maximum(.00001,trial))/slope,0.,1.)
    scale=.56/slope;lower=np.arctan(-center/scale)
    width=np.arctan((1.-center)/scale)-lower
    v[g,0]=(center+scale*np.tan(lower+v[:,0]*width))[g]
    qm=1./(scale*width*(1.+((v[:,0]-center)/scale)**2))
    den=flat+(1.-flat)*qm*qe*qp
    assert min(den)>=flat and np.all((x>=0.)&(x<=1.))
    return x,-np.log(den)
def choose(h,model,ap,point,p0,flat):
    # Conditional multiple-try importance sampling. The average over
    # the K possibilities is estimated with ONE expensive sky solve.
    # Conditional on this finite candidate set its expectation is
    # exactly the ordinary K-point estimator, even for Sobol points.
    K,N,_=point.shape
    obj=params(h.a,h.A.d,h.A.d['mass'],1)
    rv=h.rv.rv
    assert hasattr(rv,'linear')
    odds=[];xs=[];cor=[];check=0.
    # These velocity weights only define candidate choice, never the
    # final likelihood. Evaluate the complete jitter and sign integrals
    # for the chosen point below.
    W=rv.linear.w[0]
    base=rv.y
    def box(r):
        mu=(r@W)/W.sum()
        return -.5*(((r-mu[:,None])**2)@W)
    for pp in point:
        a,adj=draw(h,model,pp,p0,flat)
        q=orbit(obj,.5*600.**a[:,8],a[:,9:14],h.plx,13.**a[:,7])
        va=ap.shift(q['par'],h.plx,0)
        prior=-np.minimum(35.,.5*np.sum(((va-va.mean(axis=1)[:,None])/.13)**2,axis=1))
        v=velocity(q['par'],h.plx,rv.t)
        approx=np.logaddexp(box(base-v),box(base+v))
        odds.append(.7*(prior+approx+adj));xs.append(a);cor.append(adj)
    odds=np.array(odds)
    P=.24/K+.76*np.exp(odds-logsumexp(odds,axis=0))
    assert np.min(P)>0 and max(abs(P.sum(axis=0)-1.))<1.e-9
    i=(np.cumsum(P,axis=0)<h.rng.random(N)[None,:]).sum(axis=0)
    j=np.arange(N)
    a=np.array(xs)[i,j];adj=np.array(cor)-np.log(K*P)
    # Exhaustive conditional identity for both the prior and a
    # nonlinear function of the orbit, checked for every block.
    shape=np.cos(np.array(xs)[:,:,13]*T)**2
    for g in (1.,shape):
        e=np.max(abs(np.mean(np.exp(cor)*g,axis=0)-np.sum(P*np.exp(adj)*g,axis=0)))
        check=max(e,check)
    assert check<1.e-8,check
    return a,adj[i,j],check
def narrow(tag,rep,kind,vis,band,reps,multi=0):
    level=13
    flat=.38 if rep%2==0 else .72
    p0=FOCUS[band]
    h,r=prepare(tag+band+('_x'+str(rep)if multi else ''),'h23','common','rMass',rep%8,level,reps,kind,vis,'high',False,flat)
    r.update(rep=rep,chain=rep%8,candidates=2**multi)
    model=Map(vis,kind);h.rv=Signed(h);ap=AP();ap.initial(h)
    x=qmc.Sobol(15,seed=r['base_seed']).random_base2(level+reps+multi).reshape(-1,h.N*(2**multi),15)
    error=0.
    r.update(tag=tag,band=band,center=p0,lower=1./(1./p0+1./1900.),upper=1./(1./p0-1./1900.))
    r['band_prior']=np.log(r['upper']/r['lower'])/L
    ar=defaultdict(list);terms=defaultdict(list)
    # Add directly measured shifts as separate stress tests. Distinct
    # extractions of an exposure are never multiplied.
    alt=rd(XDIR/'sdss_line_shifts.csv')
    for k in ('main','width','clean','broad'):
        g=[b for b in alt if b['mask']==k and b['key']=='w23']
        assert len(g)==3 and [int(x['i'])for x in g]==[0,1,2]
        y=np.array([float(x['velocity'])for x in g])-ap.z
        assert np.ptp(y)<.6
        setattr(ap,'dv_'+k,y)
    for j,point in enumerate(x):
        h.rng.shuffle(point)
        if multi:
            a,adj,err=choose(h,model,ap,point.reshape(-1,h.N,15),p0,flat)
            error=max(err,error)
        else:a,adj=draw(h,model,point,p0,flat)
        par,sky,_,_,keep,guard=h.solve(a,'high',1,False)
        assert min(par['pA'])>=r['lower']-1.e-10 and max(par['pA'])<=r['upper']+1.e-10
        cases,span,total=ap.add(h,keep)
        U=ap.long;V=ap.shift(h.last_apar,h.plx,0)
        v0=np.stack((U,-U),1);v1=np.stack((U+V,-U-V,U-V,-U+V),1)
        rv=h.rv
        for k in ('main','width','clean','broad'):
            y=getattr(ap,'dv_'+k)
            def score(v):
                return offset(y,ap.s,v)-offset(y,ap.s,np.zeros(3))
            cases['pixel_'+k]=(meanlog(rv.z+score(v0)),meanlog(rv.v+score(v1)))
        # Per-epoch free velocity dispersion averaged before model
        # comparison. Published DR17 velocity, nonzero plate scatter.
        z0=[];z1=[];ref=[]
        grid,w=leggauss(24)
        for e,wt in zip(.003*(1./.003)**((grid+1.)*.5),w):
            s=np.hypot(ap.s,e)
            z0.append(offset(ap.y,s,v0)+np.log(wt))
            z1.append(offset(ap.y,s,v1)+np.log(wt))
            ref.append(offset(ap.y,s,np.zeros(3))+np.log(wt))
        a0=logsumexp(z0,axis=0)-logsumexp(ref)
        a1=logsumexp(z1,axis=0)-logsumexp(ref)
        cases['free']=(meanlog(rv.z+a0),meanlog(rv.v+a1))
        for key,(u0,u1) in cases.items():
            terms[key+'0'].append(u0);terms[key+'1'].append(u1)
        q=rv.v
        for key,v in dict(adj=adj,ok=keep,freq=np.log(par['pA']/r['lower'])/np.log(r['upper']/r['lower']),
                 mass=a[:,7],e=a[:,9],cos=a[:,10],phase=np.cos(2.*T*(a[:,11]+a[:,13]-.5)),
                 p=par['pA'],planet=par['planet'],amp=par['ampA'],ecc=h.last_apar[:,1],span=span,
                 near=(np.exp(q-logsumexp(q,axis=1)[:,None])*(total<=.3)).sum(axis=1),
                 wide=ap.wide,**sky).items():
            ar[key].append(v)
        if j==0:print(r,ap.err,ap.test,np.mean(keep),flush=True)
    d=records(ar);A=records(terms)
    m=d['ok'];W=d['adj'];L0=logsumexp(W[m]);check=np.exp(W-logsumexp(W))
    label=dict(**r,n=len(m),used=int(sum(m)),base_mass=np.exp(L0))
    summary=[];bands=[]
    for case in cases:
        g=dict(**label,case=case)
        for name in ('null','A','B','both'):
            v=d[name]+W+A[case+str(int(name in ('A','both')))]
            z=logsumexp(v[m]);b=np.exp(v[m]-z)
            g[name]=z-L0;g[name+'_ess']=1./(b@b);g[name+'_peak']=max(b)
            u1=logsumexp(np.where(m,v,-np.inf).reshape(-1,h.N),axis=0)
            u2=np.exp(u1-z)
            g[name+'_skyess']=1./(u2@u2);g[name+'_skymax']=max(u2)
            if name=='A':
                for k in ('p','planet','amp','ecc','span','wide','near'):
                    g[k]=b@d[k][m]
                for radius in (.1,.25,.5):
                    zeta=m&(abs(1./d['p']-1./p0)*1900.<radius)
                    ll=logsumexp(v[zeta])
                    z0=logsumexp((d['null']+W+A[case+'0'])[zeta])
                    w=np.exp(v[zeta]-ll)
                    bands.append(dict(**label,case=case,radius=radius,visits=sum(zeta),
                           A=ll-L0,null=z0-L0,ess=1./(w@w),peak=max(w),mass=np.exp(ll-z)))
        summary.append(g)
    audit=dict(**label,identity=error,norm=np.mean(np.exp(W)),prob=sum(check[m]),velocity=ap.err,difference=ap.test,axis=h.checkshort,sky=h.error,
           **{k:check@d[k]for k in ('freq','mass','e','cos','phase')},**h.rv.rv.diag())
    out=WIN/tag;out.mkdir(exist_ok=True,parents=True)
    tail='_'.join([kind,vis,band,str(rep)])+'.csv'
    for f,g in [('evidence',summary),('audit',[audit]),('sub',bands)]:save(out/(f+'_'+tail),g)
if __name__=='__main__':
    tag,kind,vis,band,count=sys.argv[1:6]
    pairs=list(product(kind.split(','),vis.split(','),band.split(',')))
    rep,i=divmod(int(os.environ.get('SLURM_ARRAY_TASK_ID',0)),len(pairs))
    narrow(tag,rep,*pairs[i],int(count),int(sys.argv[6])if len(sys.argv)>6 else 0)
