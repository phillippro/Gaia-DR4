"""Condition HIP 66074's two absolute Gaia tracks on the stellar velocities.

The RV likelihood has been used once in vel_integral.py. Integrate the
remaining 3-D direction of the stellar reflex and the full independent B
photocentre orbit. The slot switch is a sky-only diagnostic, not a physical
model in which A velocities arise from a distant moon.
"""
from vel_integral import *
import check
def critical(t,p,e,f):
    # Independent bracketed solution, even arbitrarily close to periastron.
    q=T*((t/p+f+.5)%1.-.5)
    v=np.array([brentq(lambda u:u-e*math.sin(u)-r,-3.15,3.15,xtol=1.e-14)for r in q])
    c=np.sqrt(1.-e*e);s=T/p/(1.-e*np.cos(v))
    return np.c_[np.cos(v)-e,c*np.sin(v)],np.c_[-np.sin(v)*s,c*np.cos(v)*s]
check.orbit=critical
from scipy.special import ndtr
L_B=1.550519768e-8
JREF=ll.JD-(ll.JD-2443144.5003725)*L_B-6.55e-5/86400.
OUT=HERE/'joint';BIG=SAVE.parent/'joint21'
def orbitv(p,ci,node):
    # Stellar orbital elements. In this convention Z and velocities are
    # positive for recession. Ω below rotates east towards north.
    per,e,t0,w,k=p[:,:5].T
    sin=np.sqrt((1.-ci)*(1.+ci))
    length=k*per*np.sqrt(1.-e**2)/(1000.*T*KV)/sin
    return np.c_[per/(1.-L_B),e,(JREF-t0-V0)/per,length,ci,node,w]
def checkvel(v,p):
    t=np.array([2454940.,2457411.,2459962.76,2460625.57,2460628.1])
    o=choose(t-V0,p)
    m=(t-JREF)/(1.-L_B)
    r=[]
    for a,b in zip(v,o):
        P,e,f,L,C,node,w=a
        z=kepler(m,P,e,-P*f)
        d=T/P/(1.-e*(z[:,0]+e))
        k=math.sqrt(1.-C*C)*L*KV*1000./(1-L_B)
        y=k*d*(-np.sin(w)*z[:,1]/np.sqrt(1-e*e)+np.cos(w)*(z[:,0]+e)*np.sqrt(1.-e*e))
        r.append(abs(y-b).max())
    assert max(r)<1.e-6
    return max(r)
def cond(c,r):
    if c in ('w21-fine-deltaPi','w21-fine-deltaPi-clock'):j=r%3
    else:j=r%2
    return j
def drawsky(c,m,j,u):
    with np.load(base(c,m,j))as f:
        ix=np.searchsorted(f['w'].cumsum(),u)
        z=f['U'][ix];L=f['ll'][ix]
        ref=float(f['logz'])
    return z,L,ref
def orbital_check(h,U,Q,slot,cnt=5):
    diffs=[]
    h.model=slot
    for k in range(cnt):
        if slot&1:h.u[14:21]=Q[k,:7]
        if slot&2:h.u[21:28]=Q[k,-7:]
        diffs.append(h.inspect(U[k]))
    return max(diffs)
def sample(h,U,mode,A=None,B=None):
    h.model=mode
    ll=np.empty(len(U));pi=np.empty(len(U))
    for j,u in enumerate(U):
        if mode&1:h.u[14:21]=A[j]
        if mode&2:h.u[21:28]=B[j]
        ll[j]=h.eval(u);pi[j]=h.o[16]
    assert np.isfinite(ll).all()
    return ll,pi
def logmean(a):
    return logsumexp(a)-np.log(len(a))
def norm(a):
    return np.exp(a-logsumexp(a))
def run(c,r,pow2,tag,branch=2,version='core'):
    n=1<<pow2;seed=nam(f'jointstar-{c}-{branch}-{r}-{version}')
    start=time.time();j=cond(c,r)
    h=Basis(c,branch)
    z=qmc.Sobol(13,scramble=True,seed=seed).random_base2(pow2)
    # The 3-D planet is shared across epochs, never between stars.
    # Raw source samples are independent and stratified before resampling.
    vfile0=SAVE/('independent_'+str(r%8)+'.npz')
    with np.load(vfile0)as f:p=f[version]
    p=p[(len(p)*z[:,0]).astype(int)]
    U,L,ls=drawsky(c,branch,j,z[:,1])
    ci=2.*z[:,2]-1.;node=T*z[:,3];v=orbitv(p,ci,node)
    Ms=.705+.025*ndtri(z[:,4])
    assert Ms.min()>.45
    M=minimum(Ms,v[:,3],np.ones(n),p[:,0])
    dx=checkvel(v[:64],p[:64])
    # The mirrored perturbation gives exactly the same relative B - A.
    b=v.copy();b[:,5]+=np.pi
    Q=orbital_check(h,U,v,1)
    Q=max(Q,orbital_check(h,U,b,2))
    Q=max(Q,orbital_check(h,U,np.c_[v,b],3))
    q0,pi0=sample(h,U[:32],0)
    err=np.max(abs(q0-L[:32]));assert err<1.e-7,err
    a,pi=sample(h,U,1,A=v);mirror,_=sample(h,U,2,B=b)
    d=a-L;dm=mirror-L
    # Independent 10-300 d, .001-.1 mass fraction. The bound subsystem
    # mass scale and no-light assumption of the survey are left unchanged.
    shortP=10.*30.**z[:,5];fraction=.001*100.**z[:,6]
    length=fraction*(h.meta[3]*(shortP/Y)**2)**(1./3.)
    w=np.c_[shortP,.8*z[:,7],z[:,8],length,2*z[:,9]-1,T*z[:,10],T*z[:,11]]
    B,_=sample(h,U,2,B=w);AB,_=sample(h,U,3,A=v,B=w)
    vals=dict(physical=d,mirror=dm,moon=B-L,both=AB-L)
    rows=[]
    tilt={'isotropic':np.zeros(n),'uniform_i':np.log(2./np.pi)-.5*np.log1p(-ci*ci)}
    sets=dict(M=M,cosi=ci,i_east=np.degrees(np.arccos(ci)),i_north=np.degrees(np.arccos(-ci)),tilt=np.degrees(np.arccos(abs(ci))),
               alpha=v[:,3]*pi,parallax=pi,P=p[:,0],omega=np.rad2deg(p[:,3]),e=p[:,1],K=p[:,4])
    for label,var in tilt.items():
        for k,G in vals.items():
            x=norm(G+var);zz=logmean(G+var)-logmean(var)
            row=dict(case=c,clock=version,key=k,prior=label,m=branch,rep=r,source=j,seed=seed,N=n,
                log_sky=ls,log_ratio=zz,mean_ratio=np.exp(zz),ess=1./(x@x),peak=x.max(),
                half=abs(logmean((G+var)[:n//2])-logmean((G+var)[n//2:])),
                check=Q,velocity=dx,base_err=err,sec=time.time()-start)
            if k in ['physical','mirror','both']:
                for t,f in sets.items():qstats(row,t,x,f)
                for a0 in (1,2,3,5,7,13,30):
                    row['above'+str(a0)]=x@(M>a0)
                row['large_alpha']=x@(sets['alpha']>.15)
                row['face15']=x@(sets['tilt']<15.)
                row['retro_north']=x@(ci>0)
                row['prior_above3']=norm(var)@(M>3)
            if k in ('moon','both'):
                qstats(row,'mB',x,fraction*h.meta[3]*J)
                row['above_1B']=x@(fraction*h.meta[3]*J>1.)
            rows.append(row)
    OUT.mkdir(exist_ok=True,parents=True);BIG.mkdir(exist_ok=True,parents=True)
    name=f'{tag}_{c}_{version}_{branch}_{r}'
    if tag!='pilot':
        np.savez_compressed(BIG/(name+'.npz'),U=U,LL=L,v=v,V=p,Ms=Ms,node=node,short=w,**vals,**sets)
    write(OUT/(name+'.csv'),rows)
    print(name,[round(u['mean_ratio'],4)for u in rows],rows[0]['M50'],rows[0]['M95'],Q,dx,err,time.time()-start)
def main():
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    tag,clocks,branches,N,spec=sys.argv[1:6]
    cases=spec.split(',');opts=list(product(clocks.split(','),list(map(int,branches)),cases))
    r,j=divmod(i,len(opts));version,mask,c=opts[j]
    start=int(sys.argv[6])if len(sys.argv)>6 else 0
    run(c,r+start,int(N),tag,mask,version)
if __name__=='__main__':main()
