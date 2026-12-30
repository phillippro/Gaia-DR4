"""Signed assignment checks on the G 124-62 image series.

For each body drawn around B, put the opposite reflex displacement
on C. This keeps every predicted separation (including the HST and Keck
points) exactly fixed. Use the same prior measure for both labels. The
matched mass on C changes with host mass. Include a control that removes
the absolute information and an ideal discrimination calculation with
fixed waveform, orbital solution and noise.
"""
from pair_orbit import *
from scipy.special import ndtr
def reduced(metric,j):
    g=metric.g;K=metric.K
    C=metric.L*j;A=np.eye(C.shape[1])+C.T@K@C
    return K-K@C@np.linalg.solve(A,C.T@K)
def ideal(path,model,form,power):
    m=make(model,form,80)
    c=m.C;n=c.n
    r=make(model,'rel',80)
    results=[]
    seed=zlib.crc32(f'pixel_ideal_{model}_{power}'.encode())
    M=92.;F=.5
    u=qmc.Sobol(5,seed=seed).random_base2(power)
    pset=[1.,3.,10.,19.357,30.,100.,200.,300.]
    # Weak physical perturbations versus a nominal host in the centre
    # of the posterior. Do not assume the imaging orbits are known
    # well enough for an actual search at the oracle threshold.
    for p in pset:
        n0=len(u)
        tr,mp,ratio,alpha=inner(np.tile([195.,.22],(n0,1)),np.full(n0,2*M),np.full(n0,F),np.full(n0,p),
                                 np.full(n0,1./M),'B',u)
        v=c.project(predict(tr,c.t))
        d=np.c_[v,v*0.]
        b=np.c_[v,-v]
        a=np.c_[v*0.,-v]
        assert np.max(abs(r.K@d[:12].T))<1.e-9
        for noise in (.0,.5,1.25,2.5):
            K=reduced(m,noise)
            for typ,x in [('identification',d),('B',b),('C',a)]:
                y=np.sqrt(np.maximum(0.,np.sum((x@K)*x,1)))
                for mass in (1.,3.,5.,9.,13.,20.):
                    z=y*mass
                    info=dict(model=model,form=form,noise=noise,period=p,host=M,mp=mass,seed=seed,kind=typ,
                          n=n0,amp=alpha[0]*mass,dist10=np.quantile(z,.10),dist50=np.median(z),dist90=np.quantile(z,.90),
                          correct=np.mean(ndtr(z*.5)),b10=np.mean(ndtr(z*.5-np.log(10.)/z)),
                          b100=np.mean(ndtr(z*.5-np.log(100.)/z)),above3=np.mean(z>=3.),threshold3=np.median(3./y))
                    results.append(info)
    path.mkdir(exist_ok=True)
    save(path/('ideal_'+model+'_'+form+'.csv'),results)
def pair(tag,model,form,power,rep):
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    source='hold'
    m=make(model,form,80)
    control=Spectrum(m.C,'rel',80)
    c=m.C;n=c.n
    seed=zlib.crc32(f'pixel_copy_{tag}_{rep}'.encode())
    U=qmc.Sobol(12,seed=seed).random_base2(power)
    N=len(U);H,M,W=base_arrays(source,rep,seed)
    ix=sample(W,U[:,0]);p=H[ix];mass=M[ix]
    F=.5+.045*ndtri(U[:,1])
    ts,Z,V=prepare(source);C=np.linalg.inv(V)
    time=np.r_[c.t,ts]
    obs={k:defaultdict(list)for k in ('broad','high')}
    we=0.;error=0.
    for i in range(0,N,2048):
        s=slice(i,i+2048)
        sky=predict(p[s],time)
        base=c.project(sky[:,:n])-c.reference()
        o=Z[None]-sky[:,n:]
        X0=distance(base,None,'B',F[s])
        t0=m.solve(X0);r0=control.solve(X0)
        for law,j in obs.items():
            b,h=draw(p[s],mass[s],F[s],U[s],'B',law)
            # Match angular amplitude at fixed total mass of each subsystem.
            mp=h['mass']*(F[s]/(1.-F[s]))**(2./3.)
            pars,_,rc,alpha=inner(p[s],mass[s],F[s],h['period'],mp/(mass[s]*F[s]),'C',U[s,7:12])
            # The lower pericentre cutoff can differ at the two masses.
            # Copy the actual eccentricity instead of its prior quantile.
            # Retain only the common support in both comparisons.
            relC=(mass[s]*F[s]/J*(h['period']/Y)**2)**(1./3.)
            rc=rc*(1.+pars[:,1])/(1.+b[:,1])
            pars[:,1]=b[:,1]
            rc=np.where(relC*(1.-pars[:,1])>=3.*71492./149597870.7,rc,0.)
            pars[:,3:]*=-1.
            dy=predict(b,time)
            if i==0:we=max(we,np.max(abs(predict(pars,time)+dy)))
            v=c.project(dy[:,:n])
            xa=distance(base,v,'B',F[s]);xb=distance(base,-v,'C',F[s])
            assert np.array_equal(xa[:,n:],xb[:,n:]) and max(abs(xa[:,:n]-xb[:,:n]-v).ravel())<1.e-10
            chi=adjustment(o,C,-dy[:,n:])
            a=m.solve(xa);d=m.solve(xb)
            nor=control.solve(xa);q=control.solve(xb)
            error=max(error,max(abs(nor-q)))
            for k,x in dict(base=t0,relative=r0,rb=nor+chi,rc=q+chi,B=a+chi,C=d+chi,P=h['period'],
                    mass=h['mass'],mC=mp,alpha=alpha,guard=np.minimum(h['guard'],rc),diff=a-d).items():
                j[k].append(x)
    assert error<1.e-7 and we<1.e-7,(error,we)
    out=[];bands=[]
    for name,vals in obs.items():
        d=records(vals);ok=d['guard']>=5.
        a=dict(model=model,form=form,rep=rep,n=N,seed=seed,law=name,pass5=ok.mean(),
               verify=we,control=error,nobs=n)
        for k in ('base','relative','B','C','rb','rc'):
            L=np.where(ok,d[k],-np.inf)
            w=np.exp(L-logsumexp(L))
            a[k]=meanlog(L)
            for t,x in support(w,ix).items():a[k+'_'+t]=x
            if k in ('B','C'):
                for y in ('mass','mC','alpha','diff'):qstats(a,k+'_'+y,d[y],w)
                a[k+'_favB']=w@(d['diff']>0.)
                a[k+'_odds10']=w@(abs(d['diff'])>np.log(10.))
        assert abs(a['rb']-a['rc'])<1.e-7
        out.append(a)
        for p1,p2 in ((.5,10.),(10.,40.),(40.,100.),(100.,300.)):
            for m1,m2 in ((0.,1.),(1.,5.),(5.,9.),(9.,13.01)):
                sub=ok&(d['mass']>=m1)&(d['mass']<m2)&(d['P']>=p1)&(d['P']<p2)
                if not sub.any():continue
                g=dict(model=model,form=form,rep=rep,law=name,p1=p1,p2=p2,m1=m1,m2=m2,n=sum(sub))
                for k in ['base','B','C','relative','rb','rc']:
                    L=d[k][sub]
                    w=np.exp(L-logsumexp(L))
                    g[k]=meanlog(L);g['ess_'+k]=1./(w@w)
                bands.append(g)
        print(name,a['B']-a['base'],a['C']-a['base'],a['B']-a['C'],we,error,flush=True)
    stem=f'{model}_{form}_{rep}.csv'
    save(dest/('copy_'+stem),out);save(dest/('bins_'+stem),bands)
if __name__=='__main__':
    tag,what,model,form,power=sys.argv[1:6]
    a=list(product(model.split(','),form.split(',')))
    r,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    if what=='ideal':ideal(WIN/tag,*a[j],int(power))
    else:pair(tag,*a[j],int(power),r)

