"""Posterior-predict independent B positions prior to using optical data.

Calculate marginal prediction densities in the Gaia tangent plane. The
whitened discrepancy uses simulated Gaia posteriors. A Gaussian with
the same moments is used to define the discrepancy only. Refit weights
with the full measurement likelihood, including uncertain colour.
"""
from paired_signal import Pair,params,qstats,WIN,save,zlib
from plate_likelihood import PlateCompanion,ColorPosition,reweight,gain,plate,SETTINGS,np
from variable_arc import empirical
from host_signal import Joint
from scipy.stats import chi2
from types import SimpleNamespace
import sys,os
def sample_sky(key,rep,N,seed):
    rng=np.random.default_rng(seed)
    if key=='w33':
        arc,info=empirical('a1','leave',1.)
        g=Pair(rep,N,primary=arc,src='vrState')
        A=g.da['cal'][:,:6]
        B=g.db['cal'][:,:6]
        vals,base=g.sky(.15)
        a=params(g.a,g.da,vals['ma'],1);b=params(g.b,g.db,vals['mb'],1)
        val=dict(piA=A[:,4],piB=B[:,4],par=vals['pi'],muE=B[:,2],muN=B[:,3],speed=vals['speed'],ratio=vals['ratio'],
            massB=vals['mb'],B1=vals['b1'],B2=vals['b2'],massA=vals['ma'],
            frac=g.db['frac'],period=g.db['h'][:,0],ecc=g.db['h'][:,1],j=g.db['j'])
        return g,a,b,B,base,val,g.err
    code='h'+key[1:]
    g=Joint('rMass',code,'common',rep,seed,N,'standard',50.)
    B=g.xB;base=g.b0+g.r0
    val=dict(piA=g.A.r0[:,4],piB=B[:,5],muE=B[:,2],muN=B[:,3],massA=g.A.d['mass'],frac=g.A.d['frac'],
             period=g.A.d['h'][:,0],ecc=g.A.d['h'][:,1],j=g.jB)
    return g,g.A,g.B,B,base,val,g.error
def stats(a,w,x):
    for k,t in x.items():qstats(a,k,np.array(t),w)
def compare(p,m,w,seed):
    # Simulate each repeated sky state with fresh measurement noise.
    # Independent evaluation of the physical covariance and whitening.
    n=len(w);r=np.random.default_rng(seed)
    C=p.C
    mean=w@m;z=m-mean
    v=C+(z.T*w)@z
    L=np.linalg.cholesky(v)
    M=np.linalg.cholesky(C)
    delta=(p.obs-mean)
    chi=np.linalg.norm(np.linalg.solve(L,delta))**2
    mix=r.choice(n,n,replace=True,p=w)
    y=z[mix]+r.normal(size=m.shape)@M.T
    sim=np.sum((np.linalg.solve(L,y.T))**2,axis=0)
    # Maximum marginal discrepancy of any night after pooling the
    # measurements at each position with inverse marginal variances.
    hs=[]
    for day in np.unique(p.night):
        for j in (0,1):
            a=np.zeros(len(delta))
            a[j::2]=1.*(p.night==day)/np.diag(v)[j::2]
            a/=np.sqrt(a@v@a)
            hs.append(a)
    H=np.stack(hs)
    actual=np.max(abs(H@delta))
    maxlin=np.max(abs(y@H.T),axis=1)
    def tail(x,y):return (1.+int(sum(x>=y)))/(len(x)+1.)
    info=dict(chi=chi,testN=n,expected=2*p.n,replicate=np.mean(sim),tail=tail(sim,chi),
        gauss=chi2.sf(chi,2*p.n),maxnight=actual,nighttail=tail(maxlin,actual),
        maxstd=np.max(abs(delta)/np.sqrt(np.diag(v))),meanE=np.mean(delta[::2]),meanN=np.mean(delta[1::2]))
    lo=[]
    for j,q in enumerate(p.rows):
        t=2*j
        h=dict(im=q['im'],mjd=q['mjd'],band=q['band'],nref=q['nref'],t=p.t[j],
            obsE=p.obs[t],obsN=p.obs[t+1],E=mean[t],N=mean[t+1],deltaE=delta[t],deltaN=delta[t+1],
            skyE=np.sqrt(max(0.,v[t,t]-C[t,t])),skyN=np.sqrt(max(0.,v[t+1,t+1]-C[t+1,t+1])),
            sigE=np.sqrt(v[t,t]),sigN=np.sqrt(v[t+1,t+1]),cov=v[t,t+1],s0=np.sqrt(C[t,t]),s1=np.sqrt(C[t+1,t+1]))
        lo.append(h)
    return info,lo
def package(tag,key,code,rep,power):
    N=1<<power
    seed=zlib.crc32(f'plate_{tag}_{key}_{power}_{rep}'.encode())
    rng=np.random.default_rng(seed+42)
    g,a,b,cal,start,vals,error=sample_sky(key,rep,N,seed)
    raw,w=reweight(start);es=1./(w@w)
    lab=dict(key=key,rep=rep,states=N,seed=seed,tag=tag,input_test=error,base=raw-np.log(N),base_ess=es)
    detail=[];orbit=[];comparisons=[]
    for mode in code.split(','):
        kind=mode if mode in SETTINGS else 'reference'
        p=plate(key,kind)
        prior=dict(vals)
        lab0=dict(**lab,mode=mode,**p.meta)
        cols=[]
        if key=='w33':
            common,band={'achromatic':(0.,0.),'flexible':(.085,.065)}.get(mode,(.05,.04))
            y=ColorPosition(b,p,common,band)
            dl=y.evaluate(check=True)
            ratio=dl.copy()
            ep=y.ch
            base=m=y.O.reshape(N,-1)+((y.f-y.mass)[:,None,None]*y.r).reshape(N,-1)
            # Prior draws give the correct dependence across nights.
            if common or band:
                l=rng.normal(0.,common,(N,1))+rng.normal(0.,band,(N,len(p.band)))
                m=m+y.r.reshape(N,-1)*(l@y.G.T)
                leakage=np.mean((y.f+l<0.)|(y.f+l>1.))
            else:leakage=0.
            lab0.update(light=y.f,common=common,chromatic=band,outside=leakage)
            post=prior.copy()
            for j,h in enumerate(p.band):cols.append((h,y.mean[:,j]))
        else:
            y=PlateCompanion(b,p)
            old=b.value(g.A.r0[:,4])
            opt,A,j=y.value(g.A.r0[:,4],rng=rng)
            ratio=opt-old
            ep=y.test(g.A.r0[:,4][:12])
            m=cal@p.X.T
            post=dict(prior,muE=A[:,2],muN=A[:,3],piB=A[:,5],j=j)
        err2,jw=reweight(start+ratio)
        h=dict(**lab0,check=ep,post=err2-np.log(N),delta=err2-raw,ess=1./(jw@jw),peak=max(jw),base_peak=max(w))
        state0=np.arange(N)<N//2
        h['change_half']=abs(gain((start+ratio)[state0],start[state0])-gain((start+ratio)[~state0],start[~state0]))
        prior_measure,exposure=compare(p,m,w,seed+200)
        h.update(prior_measure)
        for tt,j in [('before',w),('after',jw)]:
            r=dict(key=key,rep=rep,mode=mode,step=tt,tag=tag,wt=(raw if tt=='before'else err2)-np.log(N))
            stats(r,j,post if tt=='after'else prior)
            orbit.append(r)
        for label,col in cols:
            # Conditional means, not samples from the population scatter.
            h['mean_'+label]=jw@col
        if mode=='reference':
            detail.extend(dict(key=key,rep=rep,**u)for u in exposure)
        comparisons.append(h)
        print(key,rep,mode,round(h['tail'],4),round(h['delta'],2),round(h['ess']),round(h['check'],9),flush=True)
    root=WIN/tag;root.mkdir(exist_ok=True)
    for name,q in [('contrast',comparisons),('orbit',orbit),('predicted',detail)]:
        if q:save(root/f'{name}_{key}_{rep}.csv',q,list(dict.fromkeys(k for u in q for k in u)))
if __name__=='__main__':
    tag,mode,power=sys.argv[1:4]
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),3)
    key=['w23','w30','w33'][j]
    if mode=='all':mode=','.join(SETTINGS)+(',achromatic,flexible'if key=='w33'else '')
    package(tag,key,mode,rep,int(power))
