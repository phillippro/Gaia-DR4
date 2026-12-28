"""Independent Metropolis chains for the difficult HD 221287 b conditional mode."""
from direct import *
from scipy.special import ndtri
from scipy.stats import rankdata
import sys

def split_stats(series):
    x=series.T
    k=len(x[0])//2
    split=np.concatenate([x[:,:k],x[:,-k:]])
    def assess(z):
        z=ndtri((rankdata(z).reshape(z.shape)-.375)/(z.size+.25))
        cen=z-z.mean(axis=1,keepdims=True)
        within=z.var(axis=1,ddof=1).mean()
        tot=within*(1-1/k)+np.var(z.mean(axis=1),ddof=1)
        ac=np.fft.irfft(abs(np.fft.rfft(cen,n=2*k,axis=1))**2,n=2*k,axis=1)[:,:k].mean(axis=0)/k
        rho=1.-(within-ac)/tot;rho[0]=1.
        pairs=rho[:2*(len(rho)//2)].reshape(-1,2).sum(1)
        pairs=np.minimum.accumulate(pairs)
        tau=-1+2*np.sum(np.maximum(pairs,0.))
        return np.sqrt(tot/within),len(z)*k/max(1.,tau)
    r,e=assess(split)
    r2,_=assess(abs(split-np.median(split)))
    _,lo=assess((split<=np.quantile(split,.05)).astype(float))
    _,hi=assess((split>=np.quantile(split,.95)).astype(float))
    return max(r,r2),e,min(lo,hi)

def mixture(warm,g):
    # Approximate a curved local posterior using warm-up draws only. Freeze the proposal before collecting samples.
    from sklearn.mixture import GaussianMixture
    base=warm.mean(0);sc=warm.std(0)
    fit=GaussianMixture(n_components=10,reg_covar=1.e-4,max_iter=240,random_state=142).fit((warm[::2]-base)/sc)
    assert fit.converged_
    ranks=len(fit.weights_);d=len(sc)
    mean=fit.means_*sc+base
    cov=(fit.covariances_*sc[None,None,:]*sc[None,:,None])*1.18
    roots=np.linalg.cholesky(cov)
    inv=np.linalg.inv(cov)
    lbase=np.log(fit.weights_)-.5*np.linalg.slogdet(cov)[1]
    def draw(n):
        k=g.choice(ranks,n,p=fit.weights_)
        return mean[k]+np.einsum('nij,nj->ni',roots[k],g.normal(size=(n,d)))
    def log(x):
        y=x[None,:,:]-mean[:,None,:]
        return logsumexp(lbase[:,None]-.5*np.einsum('gni,gij,gnj->gn',y,inv,y),axis=0)
    return draw,log

def run(n=2800,burn=1000,chains=32,mix=0,host='HD221287'):
    st=Store()
    obj=Direct(st,groups(read(R/'rv_modes.csv'),'host'),load(R/'rv_modes.npz'),groups(read(D/'anchors.csv'),'host'),
            host,by(read(R/'masses.csv'),'planet'),load(R/'mass_samples.npz'))
    sol=obj.optimum();g=rng('RW',host)
    d=len(obj.best)
    L=np.linalg.cholesky(obj.cov)
    x=sol.x+g.normal(size=(chains,d))@L.T*1.3
    p=obj.density(x)[:,0]
    x[~np.isfinite(p)]=sol.x
    p=obj.density(x)[:,0]
    tr=[];stats=[];accepted=[];scale=2.2/np.sqrt(d)
    start=time.monotonic()
    for i in range(n+burn):
        if mix and i==burn:
            draw,log=mixture(np.concatenate(tr[max(0,burn//3):]),g)
        if mix and i>=burn and i%2==0:
            proposal=draw(chains)
            adjust=log(x)-log(proposal)
        else:
            proposal=x+scale*g.normal(size=(chains,d))@L.T
            adjust=0.
        lp=obj.density(proposal)[:,0]
        accept=np.log(g.random(chains))<(lp-p+adjust)
        x[accept]=proposal[accept];p[accept]=lp[accept]
        tr.append(x.copy());accepted.append(accept)
        if i<burn and (i+1)%50==0:
            scale*=np.exp(np.clip((np.mean(accepted[-50:])-.25)*1.6,-.30,.30))
            if i>=149:
                warm=np.concatenate(tr[max(50,i-400):])
                cov=np.cov(warm.T)
                L=np.linalg.cholesky(.93*cov+.07*obj.cov)
        if (i+1)%400==0:print(i+1,'accept',round(np.mean(accepted[-400:]),3),'elapsed',round(time.monotonic()-start,1),flush=True)
    z=np.array(tr[burn:])
    lp,lk,x,y,l,u,node=z.transpose(2,0,1)
    p=np.exp(lp);k=np.exp(lk);e=np.hypot(x,y);ci=np.tanh(u)
    q=fromK(p,obj.ms,k,e,ci)
    qstellar=fromK(p,obj.ms*(1.+g.normal(size=p.shape)*.05),k,e,ci)
    if mix:
        from posteriors import save_draws,NDRAW
        xx=z.reshape(-1,7)
        rr=rng('chain_export',host)
        sub=rr.choice(len(xx),NDRAW,replace=False)
        likelihood=obj.density(xx[sub])
        pl=likelihood[:,1]+rr.standard_t(24+obj.nd,NDRAW)*np.sqrt((24+likelihood[:,3])/(24+obj.nd)/likelihood[:,2])
        mass=obj.ms*(1+.05*rr.normal(size=NDRAW))
        post=save_draws(xx[sub],mass,pl,obj.t0,np.arange(NDRAW))
        np.savez_compressed(R/('chain_mix_'+host+'.npz'),planet=np.array([obj.key]),samples=post[None].astype('f4'),
                     fields=np.r_[load(R/'mass_samples.npz')['fields'].astype('U12'),np.array(['parallax'])])
    values=dict(P=p,K=k,e=e,ecosw=x,esinw=y,longitude=l,cosi=ci,node=node,q_fixed_mstar=q,q_marginal=qstellar)
    out=[]
    for key,v in values.items():
        lo,med,hi=np.quantile(v,[.16,.50,.84])
        r,e,t=split_stats(v)
        out.append(dict(host=host,field=key,lo=lo,median=med,hi=hi,split_rhat=r,bulk_ess=e,tail_ess=t,
                       acceptance=np.mean(accepted[burn:]),chains=chains,draws=n,burn=burn,pass_check=int(r<=1.01 and min(e,t)>=400)))
    save(R/(('chain_mix_' if mix else 'chain_')+host+'.csv'),out)
    print(out[-1],flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
