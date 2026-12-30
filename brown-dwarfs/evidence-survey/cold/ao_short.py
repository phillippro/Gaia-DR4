"""G 124-62 B or C short orbit in all three astrometric instruments.

Use the independent image-only, log-mass relative posterior. Reweight it
with the signed perturbation at each image date as well as in the Gaia
AL scene. Keep the mass of the perturbed subsystem, and hence the long
BC trajectory, fixed. C is the fainter of the two resolved close images.
"""
from ao_switch import *
from itertools import product
SHORT=AO/'inner'
RJ=71492./149597870.7
def scene(t,par,F,light,code,multi,z,reflex=None,site='B'):
    # par is the projected position of C relative to B. Reflex is
    # positive on the star supplying the light, in the same angular units.
    u=0. if reflex is None else reflex
    d=par+(-u if site=='B'else u)
    frac=curve(code,d,multi,light,z[:,3],z[:,4])
    return -F[:,None]*par+(u if site=='B'else 0.)+frac*d
def project(position,d):return np.einsum('mti,ti->mt',position,d['U'])
def inner(h,mass,F,period,q,site,v):
    n=len(mass)
    # q is m/(M_visible + m), i.e. reflex fraction of the subsystem.
    host=mass*(F if site=='C'else 1.-F)
    assert min(host)>0.
    rel=(host/J*(period/Y)**2)**(1./3.)
    cap=np.minimum(.70,1.-3.*RJ/rel);assert np.min(cap)>0.
    e=cap*v[:,0]
    c=2.*v[:,1]-1.;omega=T*v[:,2];node=T*v[:,3]
    alpha=pi*rel*q
    a,b=np.cos(node),np.sin(node);g,d=np.cos(omega),np.sin(omega)
    # TI matrix in the convention of ao_motion.predict, transposed
    # relative to the column-vector convention in paired/check.py.
    rot=alpha[:,None]*np.c_[a*g-b*c*d,b*g+a*c*d,-a*d-b*c*g,-b*d+a*c*g]
    p=np.c_[period/Y,e,v[:,4]-.5,rot]
    peri=(mass/J*h[:,0]**2)**(1./3.)*(1.-h[:,1])
    ratio=peri/(rel*(1.+e))
    return p,host*q,ratio,alpha
def images(h,t,Y,C):
    return Y[None]-predict(h,t)
def adjustment(residual,Cinv,dx):
    return np.sum((residual-.5*dx)*(Cinv@dx),axis=(1,2))
def normalize(L):
    return logsumexp(L)-np.log(len(L))
def run(tag,source,setup,code,power,rep,names):
    d=samples();pa=prior_a();mask=d['used'].astype(bool)
    if setup=='clean':mask=d['standard'].astype(bool)
    if setup=='all':mask=mask|~mask
    m=Metric(d,mask,pa,code,setup)
    t1,Z,C=prepare(source)
    assert 'hold'in source
    W=np.linalg.inv(C)
    seed=zlib.crc32(f'G124_short_{tag}_{source}_{setup}_{code}_{rep}'.encode())
    n=1<<power
    z=qmc.Sobol(12,seed=seed).random_base2(power)
    h,F,beta,ix=parameters(source,d,z)
    with np.load(BASE/f'pool_{source}_log.npz')as a:mass=a['mass'][ix]
    # Identical q and P draws for the two labels. Log q = satellite
    # mass / primary mass, with the primary excluding that satellite.
    q=.001*100.**z[:,5];f=q/(1.+q);v=z[:,7:12]
    times=np.r_[d['t'],t1]
    combos=[('none','B')]+list(product(names.split(','),('B','C')))
    out={k:defaultdict(list)for k in combos};marg=defaultdict(list);err=0.
    for i in range(0,n,2048):
        s=slice(i,i+2048)
        ref=predict(h[s],times);D0=project(ref[:,:len(d['t'])],d)
        obs=Z[None]-ref[:,len(d['t']):]
        base=scene(d['t'],D0,F[s],beta[s],code,d['multi'],z[s])
        D=m.values(base);den=logsumexp(D,axis=1)
        # Keep the jitter marginal for the base case.
        marg['jitter'].append(logsumexp(D,axis=0))
        if not i:err=max(err,m.check(base[:10]))
        for label,site in combos:
            a=out[label,site]
            if label=='none':
                a['ln'].append(den);continue
            low,high={'broad':(.5,300.),'slow':(10.,300.),'fast':(.5,40.),'high':(.5,300.),'stellar':(.5,300.)}[label]
            period=low*(high/low)**z[s,6]
            frac=f[s]
            if label=='high':
                mass1=mass[s]*(F[s]if site=='C'else 1.-F[s])
                frac=13.**z[s,5]/mass1
                assert np.max(frac)<.95
            pars,mp,guard,alpha=inner(h[s],mass[s],F[s],period,frac,site,v[s])
            delta=predict(pars,times)
            shift=project(delta[:,:len(d['t'])],d)
            dx=delta[:,len(d['t']):]*(1. if site=='C'else -1.)
            change=adjustment(obs,W,dx)
            if i==0:
                chi=lambda u:np.sum(u*(W@u),axis=(1,2))
                err=max(err,max(abs(.5*(chi(obs)-chi(obs-dx))-change)))
            a['mass'].append(mp);a['alpha'].append(alpha);a['period'].append(period);a['guard'].append(guard)
            a['image'].append(change)
            # Recompute both the unresolved centroid and the probability
            # of resolving a source. Do not keep the light fraction frozen.
            pred=scene(d['t'],D0,F[s],beta[s],code,d['multi'],z[s],shift,site)
            sky=logsumexp(m.values(pred),axis=1)
            a['sky'].append(sky)
            a['ln'].append(sky+change)
            if i==0:
                err=max(err,m.check(pred[:10]))
                if code=='constant':
                    f0=(beta[s]if site=='C'else 1.-beta[s])
                    assert max(abs((pred-base-f0[:,None]*shift).ravel()))<1.e-9
                if code=='primary'and site=='C':assert np.array_equal(pred,base)
    assert err<1.e-6
    full=np.concatenate(out['none','B']['ln'])
    jlog=logsumexp(marg['jitter'],axis=0);wj=np.exp(jlog-logsumexp(jlog))
    table=[];bands=[]
    for label,site in combos:
        a={k:np.concatenate(s)for k,s in out[label,site].items()}
        active=label!='none'
        ok=a['guard']>=5. if active else np.ones(n,bool)
        ell=np.where(ok,a['ln'],-np.inf)
        w=np.exp(ell-logsumexp(ell))
        wg=np.bincount(ix,weights=w)
        info=dict(key='w02',tag=tag,rep=rep,n=n,seed=seed,source=source,setup=setup,
                  code=code,scale=label,site=site if active else '-',verify=err,nobs=sum(mask),
                  ln=normalize(ell),full=normalize(a['ln']),base=normalize(full),
                  base_valid=normalize(np.where(ok,full,-np.inf)),ess=1./(w@w),peak=max(w),support=ok.mean(),
                  half=abs(logsumexp(ell[:n//2])-logsumexp(ell[n//2:])),outer_ess=1./(wg@wg))
        qstats(info,'jitterBase',m.j,wj)
        if active:
            info['imageOnly']=normalize(np.where(ok,full+a['image'],-np.inf))
            info['withoutImageUpdate']=normalize(np.where(ok,a['sky'],-np.inf))
            info['joint8']=normalize(np.where(a['guard']>=8.,a['ln'],-np.inf))
            info['massAbove5']=w@(a['mass']>5.)
            for k in ('mass','alpha','period','guard'):qstats(info,k,a[k],w)
            # Equal matched support for evaluating the effect of
            # each mass-period rectangle, including a no-reflex baseline.
            for p1,p2 in ((.5,3.),(3.,10.),(10.,40.),(40.,100.),(100.,300.)):
                for m1,m2 in ((0.,1.),(1.,5.),(5.,13.01)):
                    u=(a['period']>=p1)&(a['period']<p2)&(a['mass']>=m1)&(a['mass']<m2)&ok
                    if not u.any():continue
                    v0=np.exp(full[u]-logsumexp(full[u]))
                    v1=np.exp(a['ln'][u]-logsumexp(a['ln'][u]))
                    bands.append(dict(tag=tag,source=source,setup=setup,code=code,scale=label,site=site,
                               rep=rep,lo=p1,hi=p2,mlo=m1,mhi=m2,n=u.sum(),ln=logsumexp(ell[u])-np.log(n),
                               base=logsumexp(full[u])-np.log(n),ess0=1./(v0@v0),ess1=1./(v1@v1),peak=max(v1)))
        table.append(info)
        print(setup,code,label,site,info['ln']-info['base'],info['ess'],info['half'],flush=True)
    SHORT.mkdir(exist_ok=True)
    stem=f'{tag}_{source}_{setup}_{code}_{rep}'
    save(SHORT/f'inner_{stem}.csv',table,list(dict.fromkeys(k for r in table for k in r)))
    save(SHORT/f'bands_{stem}.csv',bands)
if __name__=='__main__':
    tag,sources,settings,codes,power,names=sys.argv[1:7]
    a=list(product(sources.split(','),settings.split(','),codes.split(',')))
    r,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    run(tag,*a[j],int(power),r,names)
