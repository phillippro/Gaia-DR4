"""Replay the independent binary importance test, including absolute normalization.

All expectations use the inverse of the *known* inclusion probability for unbinned
evaluation. Power-of-two scrambles are independent between seed blocks. Expect
larger variation in density tails and hidden peaks than in the central forecast.
"""
from importance import *
from prediction import components,gaussian,density,draws
from feasible import prob_leq,compact_flux
from scipy.special import stdtr
DEFAULT=list(range(901,913))

def region(p):
    s,q,u,angle,rho,te,t0=p.T
    s,q,te=np.exp(s),np.exp(q),np.exp(te)
    a=(s>1.12)&(s<1.6)&(q>.01)&(q<.08)&(u>.4)&(u<.8)&(angle>.8)&(angle<1.6)&(te>50)&(te<140)&(t0>44)&(t0<80)
    b=(s>.92)&(s<1.03)&(q>.3)&(q<.7)&(u<.09)&(angle>4.38)&(angle<4.56)&(te>34)&(te<60)&(t0>50)&(t0<70)
    return a,b
def load_seeds(seeds,nd):
    records=[]
    for seed in seeds:
        with np.load(RES/f'importance_{seed}.npz') as a:
            x=a['x']; o=a['offset']
            n=len(x)
            use=a['chosen']; pi=a['pi']
            h=a['baseline']
            assert len(use)==len(h)==len(np.unique(use))
            assert np.all((pi>0.)&(pi<=1.)) and np.all(a['grid']==gap_grid(nd.ev))
            assert np.all(np.isin(np.flatnonzero(pi==1),use))
            assert len(x)&(len(x)-1)==0
            # Validate density-ratio term for the saved Sobol sample.
            xx,oo=draw(int(np.log2(n)),seed)
            assert np.allclose(o,oo,rtol=1.e-8,atol=1.e-8) and np.allclose(x,xx,atol=1.e-9)
            p=physical(x[use],True)
            hi=a['gap']/h[:,:nd.ev.m].max(axis=1)[:,None]
            d1,d2=region(p)
            records.append(dict(h=h,x=x[use],p=p,seed=np.full(len(use),seed),
                   n=np.full(len(use),n),ratio=hi.max(axis=1),ratio4=hi[:,::4].max(axis=1),
                   pi=pi[use],offset=o[use]-np.log(pi[use]),coarseT=a['coarse_t'][use],
                   coarseJ=a['coarse_j'][use],base=allowed(x[use]),mode811=d1,mode813=d2))
    return {k:np.concatenate([d[k] for d in records]) for k in records[0]}

def scores(ev,Q,projZ,K,ncol=48,neta=16,span=0.):
    u,w=quadrature(ncol); a=u*3.-2.
    w=w*3.*np.exp(-.5*((a+.2)/.5)**2)/(.5*np.sqrt(2*np.pi)*(ndtr(2.4)-ndtr(-3.6)))
    sed=spectrum(a)
    if span:
        eta,wt=quadrature(neta)
        eta=1.+(eta*2-1.)*span
    else:eta=wt=[1.]
    T=[];J=[]
    log0=-.5*ev.Y**2-np.log(np.sqrt(2*np.pi)*ev.sd*U)
    for e,we in zip(eta,wt):
        c=sed.copy();c[:,-1]*=e
        q=Q@(c[:,:,None]*c[:,None,:]).reshape(ncol,-1).T
        z=projZ@c.T
        k=K@c.T
        tr,m,s=integrate(q,z,1.1)
        jt,mj,sj=integrate(q+k*k,z+k*ev.Y,1.1)
        T.append(logsumexp(tr+np.log(w),axis=1)+np.log(we))
        J.append(logsumexp(jt+np.log(w),axis=1)+np.log(we)+log0)
    return logsumexp(T,axis=0),logsumexp(J,axis=0)
def fit(ev,d,ncol=48,neta=16):
    nd=Nodes(ev)
    tr,jt,pars=likelihood(nd,d['h'],ncol,True)
    Q,projZ,K=tensor(nd,d['h'])
    t50,j50=scores(ev,Q,projZ,K,ncol,neta,.5)
    m,s,k,w,mj,sj,wj=pars
    # Integrate t4 errors over the compact flux. Store only one value per trajectory.
    lt=[];ct=[];u,v=quadrature(32)
    for i in range(0,len(m),128):
        a=slice(i,i+128)
        f=draws(m[a,:,None],s[a,:,None],1.1,u[None,None,:])
        r=ev.Y-k[a,:,None]*f
        t4=.375*(1+r*r/4.)**(-2.5)/(ev.sd*U)
        lt.extend(np.sum((t4@v)*w[a],axis=1))
        ct.extend(np.sum((stdtr(4.,r)@v)*w[a],axis=1))
    d.update(train=tr,joint=jt,train50=t50,joint50=j50,logt4=np.log(lt),tailt4=np.array(ct))
    # Thermal support test at 300 and 2000 km/s, given the fitted finite disk.
    for speed in [300,2000]:
        cap=compact_flux(np.exp(d['p'][:,4]+d['p'][:,5])*speed*86400.e5/(1+Z),1.e48)/U
        d['vs'+str(speed)]=(wj*prob_leq(mj,sj,1.10,cap[:,None])).sum(axis=1)
    return pars


def compress_mu(center,sd,weight,step=.015):
    # Aggregate nearly identical Gaussian components using weighted centers.
    # The predictive log density itself is evaluated analytically, separately.
    idx=np.floor(center/step).astype(np.int64)*100000+np.floor(sd/step).astype(np.int64)
    _,inv=np.unique(idx,return_inverse=True)
    w=np.bincount(inv,weights=weight)
    mask=w>1.e-18
    z=w[mask]
    get=lambda v:np.bincount(inv,weights=weight*v)[mask]/z
    return get(center),get(sd),z
def compressed_components(ev,m,s,k,a,step=.015):
    # Bound transient memory, and check the CDF at the actual observation
    # against direct quadrature before merging components.
    chunks=[];exact=0.
    for j in range(0,len(a),180):
        sl=slice(j,j+180)
        nz=a[sl]>1.e-16
        if not nz.any():continue
        mass=a[sl][nz]
        params=[v[sl][nz] for v in (m,s,k)]
        c,b,w=components(ev,*params,np.full(nz.sum(),1.1),mass,0.,32)
        w*=mass.sum()
        exact+=w@ndtr((ev.obs*U-c)/b)
        chunks.append(compress_mu(c,b,w,step))
    mu,sd,w=compress_mu(*map(np.concatenate,zip(*chunks)),step=step)
    assert abs(w.sum()-1.)<1.e-9
    w/=w.sum()
    return (mu,sd,w),exact

def summarize(ev,d,pars,seeds):
    m,s,k,w,*_=pars
    out=[];density_rows=[]
    for family in ['base','wide']:
        narrow=family=='base'
        inside=d['base'] if narrow else np.ones(len(w),bool)
        for seed in list(seeds)+[None]:
            take=inside&(d['seed']==seed) if seed is not None else inside
            n=sum(int(d['n'][d['seed']==j][0]) for j in (seeds if seed is None else [seed]))
            assert np.any(take)
            o=d['offset'][take]-np.log(VOLUME if narrow else 1.)
            lt=d['train'][take]+o
            lj=d['joint'][take]+o
            a=softmax(lt);b=softmax(lj)
            rec=dict(family=family,block=seed if seed else 'all',n_pilot=n,n_fine=len(lt),
                    logp=logsumexp(lj)-logsumexp(lt),
                    logp50=logsumexp(d['joint50'][take]+o)-logsumexp(d['train50'][take]+o),
                    logp4=logsumexp(lt+d['logt4'][take])-logsumexp(lt),tail4=a@d['tailt4'][take],
                    ESS_train=ess(a),ESS_joint=ess(b),max_train=a.max(),max_joint=b.max(),
                    lnZT=logsumexp(lt)-np.log(n),lnZJ_plus_const=logsumexp(lj)-np.log(n),
                    weighted_fine_pi=b@d['pi'][take])
            for key in ('mode811','mode813','vs300','vs2000'):
                g=d[key][take]
                rec['n_'+key]=int(np.sum(g>.5))
                rec['joint_'+key]=b@g
                rec['ess_'+key]=ess(b*g) if (b*g).max()>1.e-150 else 0.
            mask=d['ratio'][take]>=1.5
            rec.update(gap_train=a@mask,gap_joint=b@mask,gap_joint4=b@(d['ratio4'][take]>=1.5),
                     gap_count=int(mask.sum()),gap_ess=ess(b*mask) if (b*mask).max()>1.e-150 else 0.)
            mass=w[take]*a[:,None]
            (mu,sd,prob),exact=compressed_components(ev,m[take],s[take],k[take],mass)
            def cdf(x):return prob@ndtr((x-mu)/sd)
            rec.update(tail=exact,cdf_relative_error=cdf(ev.obs*U)/exact-1.,check_logp=np.log(prob@(gaussian((ev.obs*U-mu)/sd)/sd)))
            for q,key in zip([.16,.5,.84],['q16','median','q84']):
                rec[key]=brentq(lambda x:cdf(x)-q,40.,160.)
            assert abs(rec['cdf_relative_error'])<.001
            assert abs(rec['check_logp']-rec['logp'])<.003
            out.append(rec)
            print(family,rec['block'],*(round(rec[k],5) for k in ['median','logp','logp4','logp50',
                 'ESS_train','ESS_joint','max_joint','joint_mode811','joint_mode813','gap_joint']),flush=True)
            if seed is None:
                # Keep the same displayed flux grid as the other models.
                for x in np.linspace(85.,106.,106):
                    density_rows.append(dict(name=family,G=x,pdf=prob@(gaussian((x-mu)/sd)/sd),cdf=cdf(x)))
    return out,density_rows
def run(seeds=DEFAULT,diagnostic=False):
    ev=Event()
    d=load_seeds(seeds,Nodes(ev))
    pars=fit(ev,d)
    t,j=likelihood(Nodes(ev),d['h'],96)
    for key,ref in [('train',t),('joint',j)]:
        print('colour quadrature max',key,max(abs(d[key]-ref)),flush=True)
    output,den=summarize(ev,d,pars,seeds)
    if not diagnostic:
        write('importance_scores.csv',output)
        write('importance_density.csv',den)
        write('importance_checks.csv',[dict(stage=key,max_diff=max(abs(d[key]-ref)),
              q99=np.quantile(abs(d[key]-ref),.99)) for key,ref in [('train',t),('joint',j)]])
    return output
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('seeds',nargs='*',type=int)
    a=p.parse_args()
    run(a.seeds or DEFAULT,bool(a.seeds))
