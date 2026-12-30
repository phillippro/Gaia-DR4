"""Posterior apparent acceleration in absolute sky coordinates.

Read the full joint orbital sample. Conditional on that sample, the
linear nuisance parameters have a Gaussian posterior. Retain its
covariance, including correlations with proper motion and parallax.
"""
from inner_field import *
def posterior(h,v,ref,rg):
    h.model=1;h.u[14:28]=v[2:16]
    D,y,C=h.design(np.log(v[:2]/.006)/9.)
    B=solve_triangular(np.linalg.cholesky(C),np.c_[D,y],lower=True)
    r=np.zeros((h.extra,B.shape[1]));r[:,:h.extra]=np.eye(h.extra)
    B=np.vstack((B,r));Q,L=np.linalg.qr(B[:,:-1])
    g=Q.T@B[:,-1];z=B[:,-1]-Q@g
    x=solve_triangular(L,g)
    assert h.K==15
    test=max(abs(x[h.extra+6]-ref[1]),abs(z@z-ref[2]))
    return (x+solve_triangular(L,rg.normal(size=len(g))))[h.extra:],test
def run(folder,key,frame,case,power,rep,tag):
    n=1<<power
    seed=vf.nums('accel_1'+key+frame+case+str(rep));rg=np.random.default_rng(seed)
    h=build(key,frame);d=vf.dataset(key,case)
    if folder=='bright':
        v,distinct,base=anchor(key,frame,case,rep,n,rg)
    else:
        with np.load(vf.STORE/folder/f'{key}_{frame}_{case}_{rep}.npz')as f:
            p=vf.norm(f['base']+f['keep'][:,0]);base=1./(p@p)
            sel=np.minimum(len(p)-1,np.searchsorted(p.cumsum(),(np.arange(n)+rg.random())/n));rg.shuffle(sel)
            distinct=len(np.unique(sel));v={k:f[k][sel]for k in ['x','z','keep','jit','mass','star']}
    start=monotonic();Z=[];err=0.
    for a,b in zip(v['z'],v['keep']):
        r,check=posterior(h,a,b,rg)
        Z.append(r);err=max(err,check)
    assert err<1.e-5
    z=np.asarray(Z)
    w=np.ones(n)/n
    out=dict(folder=folder,key=key,frame=frame,rv=case,rep=rep,N=n,seed=seed,ess=base,unique=distinct,qr=err,prior=h.meta[5],nH=h.ng-h.nGaia)
    pi=z[:,6];assert pi.min()>0.
    for j,letter in enumerate(('A','B')):
        ax,ay=z[:,11+2*j:13+2*j].T
        a=np.hypot(ax,ay)
        sigma=np.cov(np.c_[ax,ay].T)
        m=np.array([np.mean(ax),np.mean(ay)])
        out[letter+'_R']=sigma[0,1]/np.sqrt(sigma[0,0]*sigma[1,1])
        out[letter+'_snr']=np.sqrt(m@np.linalg.solve(sigma,m))
        for k,x in [('east',ax),('north',ay),('norm',a),('mpsyr',a/pi*vf.V*1000./Y)]:vf.qstats(out,letter+'_'+k,x,w)
    # Maximum acceleration from the wide object at its projected
    # separation, including the deliberately generous 150 MJ scenario.
    rr=float(systems[key]['projected_au']);out['rho_au']=rr
    out['A_bound']=T*T*np.median(pi)*h.meta[3]/rr**2
    out['A_bound150']=T*T*np.median(pi)*150./J/rr**2
    for k,x in [('parallax',pi),('m0',v['mass']),('P0',v['x'][:,0])]:vf.qstats(out,k,x,w)
    # Diagnostic marginal slope integral at the *same* nuisance
    # posterior. Low ESS marks a need for a dedicated refit.
    mu=np.broadcast_to((d.t-2458000.)/Y,(n,d.n))
    rv=d.v-vf.rv(d.t,v['x']);u,a,_=d.inner(mu,rv,v['jit'])
    for scale in [10.,100.]:
        q=1./(a+scale**-2)
        L=.5*(q*u*u+np.log(q/scale**2))
        pr=vf.norm(L);t='slope'+str(int(scale))+'_'
        out[t+'Z']=vf.logmean(L);out[t+'ess']=1./(pr@pr);out[t+'peak']=max(pr)
        vf.qstats(out,t+'rv',q*u+rg.normal(size=n)*np.sqrt(q),pr)
    dest=vf.OUT/tag;dest.mkdir(exist_ok=True,parents=True)
    out.update(sec=monotonic()-start)
    vf.save(dest/f'{key}_{frame}_{case}_{rep}.csv',[out])
    print(out['A_east50'],out['A_north50'],out['A_norm50'],out['A_snr'],out['qr'],flush=True)
if __name__=='__main__':
    tag,conf,power=sys.argv[1:4];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));a=conf.split(',');rep,j=divmod(i,len(a))
    run(*a[j].split('/'),int(power),rep,tag)
