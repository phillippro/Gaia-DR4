"""Integrate over a nightly zero point shared between Ba and Bb.

Each pair of existing importance calculations samples exactly the same wide
posterior, sky, dates, mass and orbital priors. Only the common RV variance
was changed. Use them as proposals using a partition of unity. For an
arbitrary L(s), the factors for a point in either run are L(s)/(L0+L300).
Sum the two contributions, after restoring each run's log normalizing
constant and retaining zero weight for failed draws. This is not a product
of observations or a product of posterior distributions. All dispersions
in m/s. The half-normal priors are sensitivity assumptions.
"""
from history import *
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp
def group(p,kind,mode,rep,sat,it):
    k0=kind;k1='shared' if k0=='base' else k0+'_shared'
    runs=[];zs=[]
    for key in (k0,k1):
        tag=name(key,mode,rep,sat,it)
        row,d=readpair(tag)
        with np.load(saved/('hist_'+tag+'.npz')) as f:
            u=f['idx'];main=f['main'];k=len(d['primary']);x=d['theta'][u]
            v=d['relative'][u];c=d['common'][u]
            denom=np.logaddexp(f['s0'],f['s300'])-main
            shift=main+float(row['inner_reference'])-np.log(k)
            rec=dict(log=shift-denom,x=x,cm=c,v=v,sel=d['sel'][u],plx=d['plx'][u],sat=d['sat'][u],total=d['total'][u],wide=d['wide'][u],
                     static=f['static']-main,base=shift,ref=f['s0' if key==k0 else 's300']-main)
            # Validate the two likelihoods, including the velocity omission.
            np.testing.assert_allclose(rec['ref'],0.,atol=1.e-7)
            rec['origin']=np.full(len(x),key==k1,dtype=int)
            runs.append(rec)
            zs.append(float(row['baseZ']))
    assert zs[0]==zs[1]
    a={k:np.concatenate([y[k] for y in runs]) for k in runs[0]}
    return a,zs[0]
def correlated(x,v,cm,share,r,mask):
    # Additional correlation on the quoted per-component errors only.
    ba,bb=rv_e[mask].T
    j=x[:,10,None]**2
    A=ba**2+j+share**2;D=bb**2+j+share**2;B=r*ba*bb+share**2
    det=A*D-B**2;assert (det>0.).all()
    u=rv_y[None,mask,0]-cm[:,mask]+x[:,7,None]*v[:,mask]
    w=u+rv_y[None,mask,1]-rv_y[None,mask,0]-v[:,mask]
    a=((A+D-2.*B)/det).sum(1)
    b=(((D-B)*u+(A-B)*w)/det).sum(1)
    chi=((D*u*u+A*w*w-2.*B*u*w)/det).sum(1)-b**2/a
    ld=np.log(det).sum(1)+np.log(a)
    return -.5*(chi+ld)
def integrals(x,v,c,d,keep,n=22,step=None,scale=0.):
    g,w=leggauss(n);t=(g+1.)*1200.
    ll=np.stack([velocity(x,v,c,z,keep,extra=step,scale=scale)-d for z in t])
    res={}
    for sig in (150,300,600):
        lp=np.log(w)-.5*(t/sig)**2
        lp-=logsumexp(lp)
        q=lp[:,None]+ll
        r=logsumexp(q,axis=0)
        weights=np.exp(q-r[None])
        res[sig]=(r,t@weights)
    return res
def work(kind,mode,rep,sat,it):
    start=time.time();exact()
    a,Z=group(None,kind,mode,rep,sat,it)
    x=a['x'];v=a['v'];g=a['cm'];idx=a['sel']
    mask=np.ones(7,bool) if kind!='omit' else tr>=60370.
    s0=velocity(x,v,g,0.,mask);s300=velocity(x,v,g,300.,mask)
    d=np.where(a['origin']==0,s0,s300)
    # Reconstruct the original importance weights of each endpoint.
    np.testing.assert_allclose(a['base']-a['log'],np.logaddexp(s0,s300)-d,atol=2.e-7)
    result=[];orig=a['log']
    def summarize(key,y,s=None,delta=None):
        q=orig+y
        if delta is not None:q=q+delta
        log=logsumexp(q);w=np.exp(q-log)
        assert np.isfinite(log)
        z=np.bincount(idx,weights=w)
        row=dict(variant=key,kind=kind,mode=mode,rep=rep,sat=sat,it=it,baseZ=Z,ln=log,
                 ess=1./(w@w),ess_wide=1./(z@z),maxw=w.max(),maxwide=z.max(),share300=w@a['origin'],
                 mean_scale=w@s if s is not None else '')
        if key in ('shared0','shared300','half300','half600','step300','step600','alternate'):
            vals=dict(pair=x[:,6],total=a['total'],Pbin=x[:,0],J=x[:,10],f=x[:,7],Kratio=x[:,8])
            if sat:
                o=a['sat'];P=np.exp(o[:,0]);mass=a['total']-x[:,6]
                q=(P/x[:,0])**(2./3.)*(a['total']/x[:,6])**(1./3.)*(1.-o[:,2])
                vals.update(m=mass,P=P,e=o[:,2],rperi=q)
                row.update(under4=w@(q<4.),under165=w@(P<165.),above1=w@(mass>1.),above2=w@(mass>2.))
            for name,r in vals.items():
                for suf,t in zip(('05','16','50','84','95'),quant(r,w,[.05,.16,.50,.84,.95])):row[name+suf]=t
        result.append(row)
        return log
    for s in (0,75,100,150,200,300,400,500,750,1000):
        y=velocity(x,v,g,s,mask)
        if s in (0,300):
            np.testing.assert_allclose(y,correlated(x,v,g,s,0.,mask),atol=2.e-7)
            for r in (-.6,.6):
                summarize('corr%+d_s%d'%(int(r*100),s),correlated(x,v,g,s,r,mask)-d)
        summarize('shared%d'%s,y-d)
    h=integrals(x,v,g,d,mask,n=26)
    for s,(r,m) in h.items():summarize('half%d'%s,r,m)
    for s,(r,m) in integrals(x,v,g,d,mask,n=44).items():
        test=abs(logsumexp(orig+r)-logsumexp(orig+h[s][0]))
        assert test<.005,test
        result[0]['quad%d'%s]=test
    for typ,q,scales in [('step',(tr<60370.).astype(float),[300,600]),('slope',tr-tr.mean(),[8,25])]:
        if typ=='step' and kind=='omit':continue
        for scale in scales:
            y,l=integrals(x,v,g,d,mask,n=20,step=q,scale=scale)[300]
            summarize(typ+str(scale),y,l)
    # Enforce the normalized stricter period support or apply an alternate
    # mass prior. The likelihood itself is unchanged.
    if sat:
        o=a['sat'];m0=(a['total']-x[:,6])/a['total'];e=o[:,2];P=np.exp(o[:,0])
        lo=12.1346*(3./(1.-e))**1.5*np.sqrt(1.-m0)
        assert (lo<P+1.e-6).all()
        for factor in [4.,5.]:
            cut=lo*(factor/3.)**1.5
            em=np.minimum(.8,1.-factor*(12.1346*np.sqrt(1.-m0)/1000.)**(2./3.))
            shift=np.where(P>=cut,np.log(np.log(1000./lo)/np.maximum(1.e-16,np.log(1000./cut))*.8/em),-np.inf)
            summarize('peri%d'%factor,*h[300],delta=shift)
        summarize('flat_mass',*h[300],delta=np.log(m0*np.log(100.)/.099))
    # Check for support from forcing a smaller binary mass alone, keeping
    # the same outer images and perturbed internal orbit but removing reflex RV.
    r,l=integrals(x,v,a['wide'],d,mask,n=22)[300]
    summarize('static',r,l)
    if kind=='scale':
        for limit in [.001,.003,.005]:
            use=abs(x[:,-1]-1.)<limit
            summarize('plate%d'%round(limit*1000),*h[300],delta=np.where(use,np.log(.01/limit),-np.inf))
    write('cm_%s_%d_%d_%d_%d'%(kind,mode,rep,sat,it),result)
    print(kind,mode,rep,sat,it,'seconds',time.time()-start,[(u['variant'],round(u['ln'],3),round(u['ess_wide'])) for u in result if u['variant'] in ('shared0','shared300','half300','step300')],flush=True)
def plan():
    out=[('base',m,r,s,1) for m in range(5) for r in (0,1) for s in (0,1)]
    out+=[(u,m,r,s,2) for u in ['night','vary'] for m in (0,1) for r in (0,1) for s in (0,1)]
    out+=[(u,1,r,s,2) for u in ['omit','scale'] for r in (0,1) for s in (0,1)]
    return out
if __name__=='__main__':
    if len(sys.argv)==2:work(*plan()[int(sys.argv[1])])
    else:work(sys.argv[1],*map(int,sys.argv[2:]))
