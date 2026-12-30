"""Blind K2 recovery around the faint companion, conditional on transit.

Inject into the actual residuals. The primary axis is loss of light in
electrons/s. Radius ratios condition on a uniformly bright disk, chosen
BD flux and radius and a circular, transiting orbit. No geometric
probability is included in recovery.
"""
from us_bls import *
from us_map import good
from scipy.stats import qmc
import zlib
def area(r,k):
    # Overlap of a unit disk and a smaller, fully dark disk of radius k.
    a=np.zeros_like(r)
    j=(r<=1.-k)
    a[j]=np.broadcast_to(k*k,r.shape)[j]
    j=(r>1.-k)&(r<1.+k)
    z=r[j];k0=np.broadcast_to(k,r.shape)[j]
    def val(u):return np.arccos(np.clip(u,-1.,1.))
    s=np.maximum(0.,(1.+k0-z)*(z+1.-k0)*(z-1.+k0)*(z+1.+k0))
    a[j]=(val((z*z+1.-k0*k0)/(2.*z))+k0*k0*val((z*z+k0*k0-1.)/(2.*k0*z))-.5*np.sqrt(s))/np.pi
    assert a.min()>-1.e-10
    return np.maximum(a,0.)
def model(t,period,epoch,b,k,radius,mass,segments=15):
    # Midpoint subintervals of the Kepler long cadence. b is a
    # projected distance at conjunction in target radii.
    a=(mass/1047.35*(period/365.25)**2)**(1./3.)*149597870.7/71492./radius
    assert (a>1.+k).all()
    D=period/np.pi*np.arcsin(np.sqrt(((1.+k)**2-b*b)/(a*a-b*b)))
    w=t[:,None]-epoch
    u=w-period*np.rint(w/period)
    span=29.4244/1440.
    m=(abs(u)<.5*(D+span))
    i,j=np.where(m)
    dt=u[i,j,None]+span*((np.arange(segments)+.5)/segments-.5)
    ph=2.*np.pi*dt/period[j,None]
    z=np.hypot(a[j,None]*np.sin(ph),b[j,None]*np.cos(ph))
    v=np.zeros_like(w);v[i,j]=area(z,k[j,None]).mean(1)
    assert np.all(v<=(k*k)[None]+1.e-8)
    return v,D
def prepare(mode):
    if mode.endswith(('Cov','Cut')):
        s=Visit(mode[:-3])
        with np.load(TEMP/f'operator_{mode}.npz')as a:m=a['mask'];R=a['U']
    else:
        s=Visit(mode);m=good(s);R,_=s.operator('core')
    ids=np.flatnonzero(m);ix=ids[contiguous(s.t[m])]
    B=s.PrB
    query=s.test(R,s.r0)
    # Terms for evaluating the full normalization change using the
    # empirically determined references. V_i is sum over the total mask.
    # C maps a change of normalized flux in the reference visits to each
    # new fitted amplitude, incorporating the actual relative pointings.
    g=B[:,s.ap].sum(1);U=B-s.Us*g[:,None]
    v=s.W.tocoo();H=csr_matrix((v.data*np.einsum('ij,ij->i',R[v.row],U[v.col]),(v.row,v.col)),shape=s.W.shape)
    extra=np.random.default_rng(2912).normal(size=len(m))*35.
    ref=s.test(R,s.calc(s.raw+B*extra[:,None]))
    scale=s.total+g*extra;val=query+extra-scale*(H@(extra/scale))
    error=np.max(abs(ref-val))
    assert error<1.e-6,error
    np.savez_compressed(TEMP/f'transit_{mode}.npz',t=s.t,base=query,idx=ix,mult=g,tot=s.total,
        indices=H.indices,indptr=H.indptr,value=H.data,verify=error)
    print(mode,len(ix),error,flush=True)
def initialize(mode,fast=False):
    with np.load(TEMP/f'transit_{mode}.npz')as r:
        t,base,j,g,tot,Hid,Hptr,Hz,err=[r[k]for k in ('t','base','idx','mult','tot','indices','indptr','value','verify')]
    H=csr_matrix((Hz,Hid,Hptr),shape=(len(t),len(t)))
    s,x,e=get(mode,'core')
    assert np.array_equal(s,t[j])and np.max(abs(x-base[j]))<1.e-6
    W,r,m,h,w=reference(s,x,e)
    def measure(d):
        scale=tot[:,None]+g[:,None]*d
        pp=d-scale*(H@(d/scale))
        y=base[j,None]+pp[j]
        c=clean(y-med(x),W,mad(x))
        if fast:c=subtract_fast(s,c)
        return finalize(c,m)
    if fast:r=subtract_fast(s,r)
    assert np.max(abs(measure(np.zeros((len(t),1)))[:,0]-finalize(r,m)))<1.e-6
    return t,j,w,m,measure
def run(tag,mode,rad,flux,n,rep,band):
    t0,ix,w,m,measure=initialize(mode,tag.startswith('fast'))
    t=t0[ix]
    seed=zlib.crc32(f'uks_{tag}_{mode}_{rad}_{flux}_{n}_{rep}_{band}'.encode())
    u=qmc.Sobol(4,seed=seed).random_base2(n);N=len(u)
    lo,hi=(.45,15.)
    p=lo*(hi/lo)**u[:,0];epoch=t[0]+p*u[:,1]
    k=np.full(N,band)if band>0 else .08*8.**u[:,2]
    b=(1.+k)*u[:,3]if 'mid'not in tag else u[:,3]*(1.-k)
    v,D=model(t0,p,epoch,b,k,rad,49.)
    y=measure(-flux*v)
    rows=[];cost=0.
    for i in range(0,N,10):
        z=y[:,i:i+10]
        G,f,B,dt=search(t,z,w)
        cost+=dt
        for j,res in enumerate(G[0]):
            h=i+j
            C=stats_event(t,f,B,res,z[:,j],w)
            _,_,_,cyc,a=timing(t,f,B,res,None)
            d=v[ix,h];orb=np.rint((t-epoch[h])/p[h]).astype(int)
            active=d>.1*k[h]**2
            hits=a&active
            ng=len(np.unique(orb[hits]));nt=len(np.unique(orb[active]))
            frac=d[a].sum()/max(d.sum(),1.e-12)
            dr=abs(1./C['P']-1./p[h])*np.ptp(t)
            exact=(dr<.6*D[h]/p[h])and (ng>=3)and(frac>=.4)
            similar=min(abs(C['P']/p[h]-.5),abs(C['P']/p[h]-2.))<.01
            rows.append(dict(draw=h,seed=seed,tag=tag,mode=mode,rad=rad,flux=flux,k=k[h],rep=rep,period=p[h],t0=epoch[h],impact=b[h],
                       full=int(b[h]<1.-k[h]),D=D[h],geometric=d.max(),loss=flux*d.max(),ideal=flux*k[h]**2,events=nt,
                       nMatched=ng,fraction=frac,cycles=dr,matched=int(exact),harmonic=int(similar and ng>=3),
                       scale=m,normal=C['score']/m,**C))
    print(tag,mode,rad,flux,rep,band,N,cost,sum(r['matched']for r in rows),flush=True)
    out=BL/'injections';out.mkdir(exist_ok=True)
    save(out/f'{tag}_{mode}_{rad:g}_{flux:g}_{rep}_{band:g}.csv',rows)
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    if sys.argv[1]=='prepare':prepare(sys.argv[2].split(',')[i])
    else:
        tag,modes,radii,fluxes,power,bands=sys.argv[1:7]
        cases=[(m,float(r),float(f),float(k))for m in modes.split(',')for r in radii.split(',')for f in fluxes.split(',')for k in bands.split(',')]
        a,b,c,d=cases[i%len(cases)]
        run(tag,a,b,c,int(power),i//len(cases),d)
