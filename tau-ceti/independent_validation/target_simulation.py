"""Conditional block wild simulations at the actual target epochs (Target_simulation.md)."""
from study import *
from target_checks import DAYS,shape

SEED=23122567
SCENARIOS=['raw','old','visits','frozen']
def blocks(s,m,M,signs):
    r=M@(s.y[:,m]-s.corr(coefs(m,'visits')[0]))
    adj=r.copy()
    minimum=1.
    for k in np.unique(s.g):
        w=np.flatnonzero(s.g==k)
        d,Q=np.linalg.eigh(M[np.ix_(w,w)])
        minimum=min(minimum,d.min())
        assert minimum>0
        adj[w]=Q@((Q.T@r[w])/np.sqrt(d))
    return signs[:,s.g-1]*adj,minimum

def simulate():
    s=tau_star()
    A=wave(s.a,DAYS)[0]
    u=A@shape()
    n=len(s.X)
    J=project(s.X)
    M=np.eye(n)-J@J.T
    v=M@u
    Q=project(M@A)
    trials=wave(s.a,GRID)
    search=project(M@trials).transpose(0,2,1)
    uniform=np.isin(GRID,1./np.linspace(.001,.01,721))
    assert uniform.sum()==721
    signs=np.random.default_rng(SEED).choice([-1.,1.],(BOOT,s.st.groups))
    assert np.array_equal(np.arange(1,s.st.groups+1),np.unique(s.g))
    rows=[]; quant=[]; examples=[]; stars=[]
    def stats(y):
        r=y@M
        power=np.sum((r@Q)**2,axis=1)/np.sum(r*r,axis=1)
        alpha=r@v/(v@v)
        return alpha,power,np.sum(r*r,axis=1)
    def search_all(y):
        return np.sum(np.square((y@search.reshape(-1,n).T).reshape(len(y),len(GRID),4)),axis=2)
    for m,method in enumerate(METHODS):
        epsilon,minimum=blocks(s,m,M,signs)
        pred=s.corr(coefs(m,'visits'))
        for tag in SCENARIOS:
            name='visits' if tag=='frozen' else tag
            bias=s.corr(coefs(m,name)[0])
            observed=s.y[:,m]-bias
            a,p,d=stats(observed[None,:])
            c=search_all(observed[None,:])[0]/d[0]
            initial=table('tau_checks').query("fit=='base' and method==@method and model==@name").iloc[0]
            close([a[0],p[0],np.max(c)],[initial.signed_radius,initial.power_385,initial.peak_power])
            y=epsilon+((pred[1:]-bias) if tag!='frozen' else 0.)
            pair=[]
            for radius in (0.,590.):
                sim=y+radius*u
                alpha,power,ss=stats(sim)
                pair.append(alpha)
                full=np.empty((BOOT,2));peak=np.empty((BOOT,2))
                for start in range(0,BOOT,200):
                    sl=slice(start,min(start+200,BOOT))
                    score=search_all(sim[sl])/ss[sl,None]
                    for k,t in enumerate((slice(None),uniform)):
                        best=np.argmax(score[:,t],axis=1)
                        full[sl,k]=np.max(score[:,t],axis=1)
                        peak[sl,k]=GRID[t][best]
                assert 0<=full.min() and full.max()<=1.
                it=trials[np.argmin(np.abs(GRID-peak[0,0]))]
                e=residual(np.c_[s.X,it],sim[0])
                close(1-e@e/ss[0],full[0,0])
                close(np.linalg.lstsq(np.c_[s.X,u],sim[0],rcond=None)[0][-1],alpha[0])
                params=dict(method=method,model=tag,injected=radius,trials=BOOT)
                for k,t in enumerate((slice(None),uniform)):
                    z=peak[:,k];h=full[:,k];obs=np.max(c[t])
                    quantiles=[.025,.05,.25,.5,.75,.95,.975]
                    def describe(key,x):
                        return {key+f'_q{int(1000*q):03d}':val for q,val in zip(quantiles,np.quantile(x,quantiles))}
                    rows.append(dict(**params,grid=len(GRID[t]),alpha=a[0],fixed=p[0],max_power=obs,
                                     peak=GRID[t][np.argmax(c[t])],min_eig=minimum,
                                     alpha_ge=np.mean(alpha>=a[0]),alpha_le=np.mean(alpha<=a[0]),
                                     abs_alpha_ge=np.mean(abs(alpha)>=abs(a[0])),
                                     fixed_ge=np.mean(power>=p[0]),fixed_le=np.mean(power<=p[0]),
                                     max_ge=np.mean(h>=obs),max_le=np.mean(h<=obs),
                                     freq_385=np.mean(abs(z/DAYS-1)<=.02),year2=np.mean(abs(z/Y-1)<=.02),
                                     year30=np.mean(abs(z-Y)<=30),**describe('alpha',alpha),
                                     **describe('fixed',power),**describe('max',h)))
                if tag=='visits':
                    stars.append(pd.DataFrame(dict(method=method,trial=np.arange(BOOT),injected=radius,
                         alpha=alpha,fixed=power,peak_power=full[:,0],days=peak[:,0],uniform_power=full[:,1],uniform_days=peak[:,1])))
            close(pair[1]-pair[0],590.)
            print(method,tag,'finished',flush=True)
    store_table('tau_simulations',rows)
    store_table('tau_draws',pd.concat(stars,ignore_index=True))
    print(pd.DataFrame(rows).query("method=='median' and grid==842")[
       ['model','injected','alpha_le','fixed_ge','max_ge','freq_385','year30','alpha_q025','alpha_q975']].round(4).to_string(index=False))
if __name__=='__main__':simulate()

